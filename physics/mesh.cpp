#include "physics/mesh.hpp"

#include <stdexcept>

namespace thermal {
namespace {

bool normal_x(Side side) {
    return side == Side::west || side == Side::east;
}

// Series resistance across one internal face: the two adjacent half-cells plus
// the declared area-specific seam resistance. A zero added resistance (or an
// untagged face) reproduces the original two-material conductance exactly.
double contact_conductance(const Plan& plan, std::size_t a, std::size_t b,
                           bool x_axis, std::size_t seam_id) {
    const auto& left = plan.zones[plan.cell_zones[a]];
    const auto& right = plan.zones[plan.cell_zones[b]];
    const auto& g = plan.grid;
    const double added = seam_id == no_seam ? 0.0 : plan.seams[seam_id].resistance;
    if (x_axis) {
        const double area = g.dy() * g.depth;
        const double half = g.dx() / 2;
        return area / (half / left.kx + added + half / right.kx);
    }
    const double area = g.dx() * g.depth;
    const double half = g.dy() / 2;
    return area / (half / left.ky + added + half / right.ky);
}

std::size_t wall_cell(const Grid& grid, Side side, std::size_t offset) {
    switch (side) {
    case Side::west: return grid.index(0, offset);
    case Side::east: return grid.index(grid.nx - 1, offset);
    case Side::south: return grid.index(offset, 0);
    case Side::north: return grid.index(offset, grid.ny - 1);
    }
    throw std::logic_error("invalid wall side");
}

void add_contact(const Plan& plan, Mesh& mesh, std::size_t a, std::size_t b,
                  bool x_axis, std::size_t seam_id) {
    mesh.contacts.push_back(
        {a, b, contact_conductance(plan, a, b, x_axis, seam_id), seam_id});
}

WallLaw wall_law(const WallFace& face, const Boundary& bc) {
    switch (bc.kind) {
    case BoundaryKind::insulated:
        return {};
    case BoundaryKind::flux:
        return {0, 0, face.area * bc.value};
    case BoundaryKind::temperature:
        return {face.conduction, bc.value, 0};
    case BoundaryKind::convection: {
        const double film = face.area * bc.coefficient;
        const double g = 1.0 / (1.0 / face.conduction + 1.0 / film);
        return {g, bc.value, 0};
    }
    }
    throw std::logic_error("invalid wall condition");
}

}

Mesh build_mesh(const Plan& plan) {
    const auto& g = plan.grid;
    Mesh mesh;
    mesh.capacities.resize(g.size());
    mesh.contacts.reserve(g.ny * (g.nx - 1) + g.nx * (g.ny - 1));
    mesh.walls.reserve(2 * (g.nx + g.ny));

    // Map every claimed internal face to its seam id. Validation guarantees
    // the ranges are disjoint and resolve to the declared materials.
    std::vector<int> seam_of;
    if (!plan.seams.empty()) {
        seam_of.assign(internal_face_count(g), -1);
        for (std::size_t sid = 0; sid < plan.seams.size(); ++sid) {
            const Seam& seam = plan.seams[sid];
            for (std::size_t along = seam.begin; along < seam.end; ++along) {
                const std::size_t face = seam.axis == SeamAxis::x
                    ? internal_face_index_x(g, seam.line, along)
                    : internal_face_index_y(g, seam.line, along);
                seam_of[face] = static_cast<int>(sid);
            }
        }
    }
    const auto seam_id_at = [&](std::size_t face) -> std::size_t {
        return seam_of.empty() ? no_seam
                               : static_cast<std::size_t>(seam_of[face]);
    };

    for (std::size_t j = 0; j < g.ny; ++j) {
        for (std::size_t i = 0; i < g.nx; ++i) {
            const auto a = g.index(i, j);
            mesh.capacities[a] = g.volume() * plan.zones[plan.cell_zones[a]].capacity;
            if (i + 1 < g.nx) {
                const auto sid = seam_id_at(internal_face_index_x(g, i + 1, j));
                add_contact(plan, mesh, a, a + 1, true, sid);
            }
            if (j + 1 < g.ny) {
                const auto sid = seam_id_at(internal_face_index_y(g, j + 1, i));
                add_contact(plan, mesh, a, a + g.nx, false, sid);
            }
        }
    }
    for (std::size_t id = 0; id < plan.patches.size(); ++id) {
        const auto& patch = plan.patches[id];
        const auto x = normal_x(patch.side);
        const auto area = (x ? g.dy() : g.dx()) * g.depth;
        const auto distance = (x ? g.dx() : g.dy()) / 2;
        for (auto i = patch.begin; i < patch.end; ++i) {
            const auto cell = wall_cell(g, patch.side, i);
            const auto& z = plan.zones[plan.cell_zones[cell]];
            const auto k = x ? z.kx : z.ky;
            mesh.walls.push_back({cell, id, area, area * k / distance});
        }
    }
    return mesh;
}

std::vector<double> initial_field(const Plan& plan) {
    std::vector<double> field;
    field.reserve(plan.grid.size());
    for (auto zone : plan.cell_zones) {
        field.push_back(plan.zones[zone].initial);
    }
    return field;
}

double WallLaw::incoming(double cell_temperature) const noexcept {
    return drive + conductance * (temperature - cell_temperature);
}

Loads build_loads(const Plan& plan, const Mesh& mesh, std::size_t phase) {
    const auto& duty = plan.phases.at(phase);
    Loads loads;
    loads.source_watts.reserve(plan.grid.size());
    loads.wall_laws.reserve(mesh.walls.size());
    for (auto zone : plan.cell_zones) {
        loads.source_watts.push_back(duty.sources[zone] * plan.grid.volume());
    }
    for (const auto& face : mesh.walls) {
        loads.wall_laws.push_back(wall_law(face, duty.boundaries[face.patch]));
    }
    return loads;
}

}
