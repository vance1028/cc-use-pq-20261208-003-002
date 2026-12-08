#pragma once

#include "plans/plan.hpp"

#include <vector>

namespace thermal {

constexpr std::size_t no_seam = static_cast<std::size_t>(-1);

struct Contact {
    std::size_t a{};
    std::size_t b{};
    double conductance{};
    // Index into Plan::seams for a seam-tagged internal face, no_seam otherwise.
    std::size_t seam{no_seam};
};

struct WallFace {
    std::size_t cell{};
    std::size_t patch{};
    double area{};
    double conduction{};
};

struct Mesh {
    std::vector<double> capacities;
    std::vector<Contact> contacts;
    std::vector<WallFace> walls;
};

Mesh build_mesh(const Plan& plan);
std::vector<double> initial_field(const Plan& plan);

struct WallLaw {
    double conductance{};
    double temperature{};
    double drive{};
    double incoming(double cell_temperature) const noexcept;
};

struct Loads {
    std::vector<double> source_watts;
    std::vector<WallLaw> wall_laws;
};

Loads build_loads(const Plan& plan, const Mesh& mesh, std::size_t phase);

}
