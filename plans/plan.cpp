#include "plans/plan.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace thermal {
namespace {

constexpr auto unassigned = std::numeric_limits<std::size_t>::max();
constexpr Tick max_time = 7 * 24 * 60 * 60 * 1000LL;
constexpr std::uint64_t max_work = 1000000000;

bool within(double value, double low, double high) {
    return std::isfinite(value) && value >= low && value <= high;
}

template<typename Records>
void unique_names(const Records& records, const char* kind) {
    std::set<std::string> names;
    for (const auto& record : records) {
        if (record.name.empty() || !names.insert(record.name).second) {
            throw std::runtime_error(std::string("missing or duplicate ") + kind + " name: " + record.name);
        }
    }
}

void assign_zones(Plan& plan) {
    const auto& grid = plan.grid;
    auto& cells = plan.cell_zones;
    cells.assign(grid.size(), unassigned);
    for (std::size_t id = 0; id < plan.zones.size(); ++id) {
        const auto& z = plan.zones[id];
        if (z.x0 >= z.x1 || z.x1 > grid.nx || z.y0 >= z.y1 || z.y1 > grid.ny) {
            throw std::runtime_error("empty or out-of-grid zone: " + z.name);
        }
        if (!within(z.kx, 0.001, 10000) || !within(z.ky, 0.001, 10000)
            || !within(z.capacity, 1, 1e9) || !within(z.initial, 1, 3000)
            || !within(z.limit, 1, 3000)) {
            throw std::runtime_error("zone properties outside supported range: " + z.name);
        }
        for (auto y = z.y0; y < z.y1; ++y) {
            for (auto x = z.x0; x < z.x1; ++x) {
                auto& owner = cells[grid.index(x, y)];
                if (owner != unassigned) {
                    throw std::runtime_error("overlapping zone: " + z.name);
                }
                owner = id;
            }
        }
    }
    if (std::find(cells.begin(), cells.end(), unassigned) != cells.end()) {
        throw std::runtime_error("zones do not cover the grid");
    }
}

void check_patches(const Plan& plan) {
    std::array<std::vector<bool>, 4> coverage;
    for (auto side : sides) {
        coverage[static_cast<std::size_t>(side)].resize(plan.grid.length(side));
    }
    for (const auto& patch : plan.patches) {
        auto& covered = coverage.at(static_cast<std::size_t>(patch.side));
        if (patch.begin >= patch.end || patch.end > covered.size()) {
            throw std::runtime_error("empty or out-of-grid patch: " + patch.name);
        }
        for (auto i = patch.begin; i < patch.end; ++i) {
            if (covered[i]) {
                throw std::runtime_error("overlapping boundary patch: " + patch.name);
            }
            covered[i] = true;
        }
    }
    for (auto side : sides) {
        const auto& covered = coverage[static_cast<std::size_t>(side)];
        if (std::find(covered.begin(), covered.end(), false) != covered.end()) {
            throw std::runtime_error(std::string("uncovered boundary: ") + side_name(side));
        }
    }
}

// Resolve every seam to a disjoint set of internal cell faces and verify the
// declared adjacent materials. Overlapping ranges and declarations that do not
// land on a real internal interface are rejected before the solver is built.
void assign_seams(Plan& plan) {
    const auto& g = plan.grid;
    std::map<std::string, std::size_t> zone_ids;
    for (std::size_t id = 0; id < plan.zones.size(); ++id) {
        zone_ids.emplace(plan.zones[id].name, id);
    }
    std::vector<int> claimed(internal_face_count(g), -1);
    for (std::size_t sid = 0; sid < plan.seams.size(); ++sid) {
        Seam& seam = plan.seams[sid];
        if (!within(seam.resistance, 0.0, 1e6)) {
            throw std::runtime_error("seam contact resistance outside supported range: " + seam.name);
        }
        const auto name_a = zone_ids.find(seam.material_a);
        const auto name_b = zone_ids.find(seam.material_b);
        if (name_a == zone_ids.end() || name_b == zone_ids.end()) {
            const std::string& missing = name_a == zone_ids.end() ? seam.material_a : seam.material_b;
            throw std::runtime_error("seam " + seam.name + " references unknown material: " + missing);
        }
        seam.zone_a = name_a->second;
        seam.zone_b = name_b->second;

        if (seam.derived) {
            const Zone& a = plan.zones[seam.zone_a];
            const Zone& b = plan.zones[seam.zone_b];
            bool located = false;
            // The two rectangles share a vertical edge (normal along x).
            if (a.x1 == b.x0 || b.x1 == a.x0) {
                const bool a_is_west = a.x1 == b.x0;
                const std::size_t line = a_is_west ? a.x1 : b.x1;
                const std::size_t lo = std::max(a.y0, b.y0);
                const std::size_t hi = std::min(a.y1, b.y1);
                if (lo < hi && seam.begin < seam.end && seam.begin >= lo && seam.end <= hi) {
                    seam.axis = SeamAxis::x;
                    seam.line = line;
                    located = true;
                }
            }
            // ...or a horizontal edge (normal along y).
            if (!located && (a.y1 == b.y0 || b.y1 == a.y0)) {
                const bool a_is_south = a.y1 == b.y0;
                const std::size_t line = a_is_south ? a.y1 : b.y1;
                const std::size_t lo = std::max(a.x0, b.x0);
                const std::size_t hi = std::min(a.x1, b.x1);
                if (lo < hi && seam.begin < seam.end && seam.begin >= lo && seam.end <= hi) {
                    seam.axis = SeamAxis::y;
                    seam.line = line;
                    located = true;
                }
            }
            if (!located) {
                throw std::runtime_error("seam " + seam.name +
                    " range is not a segment of the shared internal edge of its materials");
            }
        } else if (seam.axis == SeamAxis::x) {
            if (seam.line == 0 || seam.line >= g.nx) {
                throw std::runtime_error("seam " + seam.name + " line must be an internal x grid line");
            }
            if (seam.begin >= seam.end || seam.end > g.ny) {
                throw std::runtime_error("seam " + seam.name + " y range is empty or out of grid");
            }
        } else {
            if (seam.line == 0 || seam.line >= g.ny) {
                throw std::runtime_error("seam " + seam.name + " line must be an internal y grid line");
            }
            if (seam.begin >= seam.end || seam.end > g.nx) {
                throw std::runtime_error("seam " + seam.name + " x range is empty or out of grid");
            }
        }

        for (std::size_t along = seam.begin; along < seam.end; ++along) {
            std::size_t face_index;
            std::size_t low_cell;
            std::size_t high_cell;
            if (seam.axis == SeamAxis::x) {
                face_index = internal_face_index_x(g, seam.line, along);
                low_cell = g.index(seam.line - 1, along);
                high_cell = g.index(seam.line, along);
            } else {
                face_index = internal_face_index_y(g, seam.line, along);
                low_cell = g.index(along, seam.line - 1);
                high_cell = g.index(along, seam.line);
            }
            if (claimed[face_index] != -1) {
                throw std::runtime_error("overlapping seam declaration: " + seam.name +
                    " shares an internal face with " + plan.seams[static_cast<std::size_t>(claimed[face_index])].name);
            }
            claimed[face_index] = static_cast<int>(sid);

            const std::size_t low_zone = plan.cell_zones[low_cell];
            const std::size_t high_zone = plan.cell_zones[high_cell];
            int orientation = 0;
            if (low_zone == seam.zone_a && high_zone == seam.zone_b) {
                orientation = 1;  // declared a is the smaller-coordinate side
            } else if (low_zone == seam.zone_b && high_zone == seam.zone_a) {
                orientation = -1;
            }
            if (orientation == 0) {
                throw std::runtime_error("seam " + seam.name +
                    " does not find an internal face between its declared adjacent materials");
            }
            if (seam.direction_sign == 0) {
                seam.direction_sign = orientation;
            } else if (seam.direction_sign != orientation) {
                throw std::runtime_error("seam " + seam.name + " materials swap sides along its range");
            }
        }
    }
}

bool valid_boundary(const Boundary& bc) {
    switch (bc.kind) {
    case BoundaryKind::insulated:
        return bc.value == 0 && bc.coefficient == 0;
    case BoundaryKind::temperature:
        return within(bc.value, 1, 3000) && bc.coefficient == 0;
    case BoundaryKind::flux:
        return within(bc.value, -1e7, 1e7) && bc.coefficient == 0;
    case BoundaryKind::convection:
        return within(bc.value, 1, 3000) && within(bc.coefficient, 0.001, 1e6);
    }
    return false;
}

void compile_calendar(Plan& plan) {
    plan.phase_ends.clear();
    Tick end = 0;
    std::uint64_t steps = 0;
    for (const auto& phase : plan.phases) {
        if (phase.duration <= 0 || phase.duration > max_time - end) {
            throw std::runtime_error("invalid phase duration: " + phase.name);
        }
        if (phase.sources.size() != plan.zones.size() || phase.boundaries.size() != plan.patches.size()) {
            throw std::runtime_error("phase does not describe every zone and patch: " + phase.name);
        }
        for (auto source : phase.sources) {
            if (!within(source, 0, 1e9)) {
                throw std::runtime_error("invalid heat source in phase: " + phase.name);
            }
        }
        for (const auto& boundary : phase.boundaries) {
            if (!valid_boundary(boundary)) {
                throw std::runtime_error("invalid boundary value in phase: " + phase.name);
            }
        }
        end += phase.duration;
        steps += (phase.duration + plan.step - 1) / plan.step;
        if (steps > max_work / plan.grid.size()) {
            throw std::runtime_error("planned cell-step budget exceeded");
        }
        plan.phase_ends.push_back(end);
    }
}

}

std::size_t Grid::length(Side side) const noexcept {
    return (side == Side::west || side == Side::east) ? ny : nx;
}

double seconds(Tick duration) noexcept {
    return static_cast<double>(duration) / 1000.0;
}

const char* side_name(Side side) noexcept {
    switch (side) {
    case Side::west: return "west";
    case Side::east: return "east";
    case Side::south: return "south";
    case Side::north: return "north";
    }
    return "unknown";
}

const char* boundary_name(BoundaryKind kind) noexcept {
    switch (kind) {
    case BoundaryKind::insulated: return "insulated";
    case BoundaryKind::temperature: return "temperature";
    case BoundaryKind::flux: return "flux";
    case BoundaryKind::convection: return "convection";
    }
    return "unknown";
}

const char* seam_axis_name(SeamAxis axis) noexcept {
    return axis == SeamAxis::x ? "x" : "y";
}

std::size_t internal_face_count(const Grid& grid) noexcept {
    return grid.ny * (grid.nx - 1) + grid.nx * (grid.ny - 1);
}

std::size_t internal_face_index_x(const Grid& grid, std::size_t line,
                                 std::size_t along) noexcept {
    return along * (grid.nx - 1) + (line - 1);
}

std::size_t internal_face_index_y(const Grid& grid, std::size_t line,
                                 std::size_t along) noexcept {
    return grid.ny * (grid.nx - 1) + along * (grid.ny - 1) + (line - 1);
}

std::uint64_t checksum(const std::string& bytes) noexcept {
    std::uint64_t hash = 14695981039346656037ULL;
    for (unsigned char c : bytes) {
        hash ^= c;
        hash *= 1099511628211ULL;
    }
    return hash;
}

std::size_t Plan::phase_at(Tick clock) const {
    if (clock < 0 || clock >= duration()) {
        throw std::out_of_range("time outside run calendar");
    }
    return static_cast<std::size_t>(std::upper_bound(phase_ends.begin(), phase_ends.end(), clock)
                                    - phase_ends.begin());
}

void validate_plan(Plan& plan) {
    const auto& g = plan.grid;
    if (g.nx == 0 || g.ny == 0 || g.nx > max_cells / g.ny
        || !within(g.width, 0.001, 100) || !within(g.height, 0.001, 100)
        || !within(g.depth, 0.0001, 10)) {
        throw std::runtime_error("invalid grid dimensions");
    }
    if (plan.step < 1 || plan.step > max_time) {
        throw std::runtime_error("step must be positive and within run horizon limit");
    }
    if (plan.zones.empty() || plan.patches.empty() || plan.phases.empty()
        || plan.zones.size() > 256 || plan.patches.size() > 256 || plan.phases.size() > 256
        || plan.seams.size() > max_seams) {
        throw std::runtime_error("expected 1 to 256 zones, patches and phases and at most 256 seams");
    }
    unique_names(plan.zones, "zone");
    unique_names(plan.patches, "patch");
    unique_names(plan.seams, "seam");
    unique_names(plan.phases, "phase");
    assign_zones(plan);
    check_patches(plan);
    assign_seams(plan);
    compile_calendar(plan);
}

}
