#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <istream>
#include <string>
#include <vector>

namespace thermal {

using Tick = std::int64_t;

enum class Side : std::size_t { west, east, south, north };
enum class BoundaryKind { insulated, temperature, flux, convection };
// Direction normal to an internal seam face: x means the face separates
// columns (its range runs along y), y means it separates rows (range along x).
enum class SeamAxis : std::size_t { x, y };

constexpr std::array<Side, 4> sides{Side::west, Side::east, Side::south, Side::north};
constexpr double reference_temperature = 273.15;

struct Grid {
    std::size_t nx{};
    std::size_t ny{};
    double width{};
    double height{};
    double depth{};
    std::size_t size() const noexcept { return nx * ny; }
    std::size_t index(std::size_t i, std::size_t j) const noexcept { return j * nx + i; }
    double dx() const noexcept { return width / nx; }
    double dy() const noexcept { return height / ny; }
    double volume() const noexcept { return dx() * dy() * depth; }
    std::size_t length(Side side) const noexcept;
};

struct Zone {
    std::string name;
    std::size_t x0{}, x1{}, y0{}, y1{};
    double kx{}, ky{}, capacity{};
    double initial{}, limit{};
};

struct Patch {
    std::string name;
    Side side{};
    std::size_t begin{}, end{};
};

// A physical assembly seam on an internal face between two material zones.
// For an explicit declaration (axis/line form), material_a is the zone on the
// smaller-coordinate side of `line` and material_b the larger-coordinate side;
// the positive report direction is material_a -> material_b, i.e. +axis.
// For the material-pair form the shared edge is derived from the zone
// rectangles and direction_sign records whether the declared order runs along
// (+1) or against (-1) the increasing axis coordinate.
struct Seam {
    std::string name;
    SeamAxis axis{SeamAxis::x};
    std::size_t line{};
    std::size_t begin{}, end{};
    std::string material_a;
    std::string material_b;
    double resistance{};  // area-specific contact resistance, m^2 K / W
    bool derived{};       // parsed as the material-pair shorthand
    int direction_sign{}; // +1: declared a is the lower-coordinate side, -1: higher
    std::size_t zone_a{static_cast<std::size_t>(-1)};
    std::size_t zone_b{static_cast<std::size_t>(-1)};
};

struct Boundary {
    BoundaryKind kind{};
    double value{};
    double coefficient{};
};

struct Phase {
    std::string name;
    Tick duration{};
    std::vector<double> sources;
    std::vector<Boundary> boundaries;
};

struct Plan {
    Grid grid;
    Tick step{};
    std::vector<Zone> zones;
    std::vector<Patch> patches;
    std::vector<Seam> seams;
    std::vector<Phase> phases;
    std::vector<std::size_t> cell_zones;
    std::vector<Tick> phase_ends;
    std::uint64_t identity{};
    Tick duration() const noexcept { return phase_ends.back(); }
    std::size_t phase_at(Tick clock) const;
};

constexpr std::size_t max_cells = 262144;
constexpr std::size_t max_seams = 256;

double seconds(Tick duration) noexcept;
const char* side_name(Side side) noexcept;
const char* boundary_name(BoundaryKind kind) noexcept;
const char* seam_axis_name(SeamAxis axis) noexcept;
std::uint64_t checksum(const std::string& bytes) noexcept;

// Flat table of every internal cell face: x-normal faces first
// (ny*(nx-1)), then y-normal faces (nx*(ny-1)). For an x-normal face at
// grid line `line` (between columns line-1 and line) with along index
// `along` (the y cell index), the index is along*(nx-1) + (line-1).
std::size_t internal_face_count(const Grid& grid) noexcept;
std::size_t internal_face_index_x(const Grid& grid, std::size_t line,
                                 std::size_t along) noexcept;
std::size_t internal_face_index_y(const Grid& grid, std::size_t line,
                                  std::size_t along) noexcept;
void validate_plan(Plan& plan);
Plan read_plan(std::istream& input);
Plan load_plan(const std::filesystem::path& path);

}
