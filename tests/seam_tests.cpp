#include "tests/support.hpp"

#include "audit/report.hpp"
#include "replay/checkpoint.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <vector>

namespace {
using namespace fixture;
using namespace thermal;

// ---------------------------------------------------------------------------
// Plan contract: both seam spellings resolve, and bad declarations are refused.
// ---------------------------------------------------------------------------

const std::string seam_plan_text = R"(# two disjoint segments of the cell|case edge
thermal-plan 1
mesh 8 4 0.8 0.4 0.05
step 1000
zone cell 0 4 0 4 2 2 1000 300 400
zone case 4 8 0 4 8 8 2000 300 400
seam fit cell case 0 2 0.0012
seam gasket cell case 2 4 0.035
patch west west 0 4
patch east east 0 4
patch south south 0 8
patch north north 0 8
phase run 1000
power cell 0
power case 0
edge west temperature 360
edge east temperature 300
edge south insulated
edge north insulated
end
)";

void seam_declarations_resolve_and_report_direction() {
    const auto p = parse(seam_plan_text);
    check(p.seams.size() == 2, "two seam declarations");
    check(p.seams[0].name == "fit" && p.seams[1].name == "gasket", "seam names");
    check(p.seams[0].derived, "derived spelling flag");
    check(p.seams[0].axis == SeamAxis::x && p.seams[0].line == 4, "shared vertical edge line");
    check(p.seams[0].begin == 0 && p.seams[0].end == 2, "seam range kept");
    near(p.seams[0].resistance, 0.0012, 1e-18, "contact resistance parsed");
    check(p.seams[0].zone_a == 0 && p.seams[0].zone_b == 1, "material ids resolved");
    check(p.seams[0].direction_sign == 1, "cell is the lower-x side");
    check(p.seams[1].direction_sign == 1 && p.seams[1].begin == 2, "second segment orientation");

    // Explicit spelling, including a reversed material order that the resolver
    // must normalise to the declared direction.
    const auto explicit_reversed = parse(R"(
thermal-plan 1
mesh 4 2 0.4 0.2 0.01
step 1000
zone cell 0 2 0 2 2 2 1000 300 400
zone case 2 4 0 2 8 8 2000 300 400
seam rev x 2 0 2 case cell 0.01
patch west west 0 2
patch east east 0 2
patch south south 0 4
patch north north 0 4
phase run 1000
power cell 0
power case 0
edge west insulated
edge east insulated
edge south insulated
edge north insulated
end
)");
    check(explicit_reversed.seams[0].direction_sign == -1, "reversed explicit order sign");
}

void seam_rejection_cases() {
    struct Bad {
        const char* from;
        const char* to;
        const char* message;
    };
    const std::array<Bad, 8> cases{
        Bad{"seam gasket cell case 2 4 0.035",
            "seam gasket cell case 2 4 0.035\nseam gasket cell case 0 1 0.01",
            "duplicate identifier"},
        Bad{"seam gasket cell case 2 4 0.035",
            "seam overlap cell case 1 3 0.02",
            "overlapping seam declaration"},
        Bad{"seam fit cell case 0 2 0.0012",
            "seam fit cell case 0 2 -0.1",
            "contact resistance outside supported range"},
        Bad{"seam fit cell case 0 2 0.0012",
            "seam fit ghost case 0 2 0.01",
            "references unknown material"},
        Bad{"seam fit cell case 0 2 0.0012",
            "seam explicit x 0 0 2 cell case 0.01",
            "internal x grid line"},
        Bad{"seam fit cell case 0 2 0.0012",
            "seam mismatch x 4 0 2 cell nope 0.01",
            "unknown material"},
        Bad{"seam fit cell case 0 2 0.0012",
            "seam outside cell case 3 5 0.01",
            "shared internal edge"},
        Bad{"seam fit cell case 0 2 0.0012",
            "seam arity cell case 0 2",
            "seam expects either"},
    };
    for (const auto& bad : cases) {
        rejects([&] { parse(replace_once(seam_plan_text, bad.from, bad.to)); }, bad.message);
    }
    // An explicit seam at a real internal line but naming materials that do not
    // bound that face must be refused rather than silently mis-assigned.
    rejects([&] {
        parse(R"(
thermal-plan 1
mesh 6 2 0.6 0.2 0.01
step 1000
zone a 0 2 0 2 2 2 1000 300 400
zone b 2 4 0 2 8 8 2000 300 400
zone c 4 6 0 2 8 8 2000 300 400
seam wrong x 4 0 2 a c 0.01
patch west west 0 2
patch east east 0 2
patch south south 0 6
patch north north 0 6
phase run 1000
power a 0
power b 0
power c 0
edge west insulated
edge east insulated
edge south insulated
edge north insulated
end
)");
    }, "does not find an internal face");
    // The max-seam cap is enforced on programmatic plans too.
    auto p = uniform(4, 2);
    p.seams.clear();
    for (std::size_t i = 0; i < 257; ++i) {
        p.seams.push_back({"s" + std::to_string(i), SeamAxis::x, 2, 0, 2,
                           "core", "core", 0.0, false, 0, 0, 0});
    }
    rejects([&] { validate_plan(p); }, "at most 256 seams");
}

// ---------------------------------------------------------------------------
// Independent reference for the 2x2 split-BC cross-section: a hand-built
// dense backward-Euler network solved with Gaussian elimination. It does not
// share code with the solver or the ledger.
// ---------------------------------------------------------------------------

struct DenseReference {
    std::vector<double> temperature;
    double good_energy{};  // J along cell -> case on y row 0
    double gasket_energy{}; // J along cell -> case on y row 1
    double cell_exchange{}; // J into the cell zone from both seam contacts
};

DenseReference dense_split_reference() {
    // Geometry mirrors parallel_split_plan() below.
    constexpr double dx = 0.1, dy = 0.1, depth = 0.01;
    constexpr double area_xf = dy * depth;  // 1e-3 m^2
    constexpr double k_cell = 3.0, k_case = 12.0;
    constexpr double r_good = 0.002, r_gasket = 0.02;
    const auto gx = [&](double ka, double kb, double r) {
        return area_xf / (dx / 2 / ka + r + dx / 2 / kb);
    };
    const double g_good = gx(k_cell, k_case, r_good);
    const double g_gasket = gx(k_cell, k_case, r_gasket);
    const double g_y_cell = area_xf / (dy / 2 / k_cell + dy / 2 / k_cell);
    const double g_y_case = area_xf / (dy / 2 / k_case + dy / 2 / k_case);
    const double g_west_cell = area_xf * k_cell / (dx / 2);
    const double g_east_case = area_xf * k_case / (dx / 2);
    constexpr double dt = 1.0;
    constexpr double c_cell = 1.0 * dx * dy * depth; // capacity 1 J/m3/K
    constexpr double c_case = 1.0 * dx * dy * depth;
    constexpr double cdt_cell = c_cell / dt;
    constexpr double cdt_case = c_case / dt;

    // Node ids row-major: 0=(cell,j0) 1=(case,j0) 2=(cell,j1) 3=(case,j1).
    std::vector<std::vector<double>> a(4, std::vector<double>(4, 0.0));
    std::vector<double> b(4, 0.0);
    const std::array<double, 4> old{300.0, 300.0, 300.0, 300.0};
    const std::array<double, 4> cdt{cdt_cell, cdt_case, cdt_cell, cdt_case};
    for (std::size_t i = 0; i < 4; ++i) {
        a[i][i] = cdt[i];
        b[i] = cdt[i] * old[i];
    }
    const auto node_edge = [&](std::size_t i, std::size_t j, double g) {
        a[i][i] += g;
        a[j][j] += g;
        a[i][j] -= g;
        a[j][i] -= g;
    };
    node_edge(0, 1, g_good);
    node_edge(2, 3, g_gasket);
    node_edge(0, 2, g_y_cell);
    node_edge(1, 3, g_y_case);
    // Wall laws: west_lo@360 on node 0, west_hi@290 on node 2,
    // east@320 on nodes 1 and 3; south/north are insulated.
    const auto wall = [&](std::size_t i, double g, double tenv) {
        a[i][i] += g;
        b[i] += g * tenv;
    };
    wall(0, g_west_cell, 360.0);
    wall(2, g_west_cell, 290.0);
    wall(1, g_east_case, 320.0);
    wall(3, g_east_case, 320.0);

    // Gaussian elimination with partial pivoting.
    for (std::size_t col = 0; col < 4; ++col) {
        std::size_t pivot = col;
        for (std::size_t r = col + 1; r < 4; ++r) {
            if (std::abs(a[r][col]) > std::abs(a[pivot][col])) {
                pivot = r;
            }
        }
        for (std::size_t j = 0; j < 4; ++j) {
            std::swap(a[col][j], a[pivot][j]);
        }
        b[col] = b[pivot];
        const double diag = a[col][col];
        for (std::size_t j = col; j < 4; ++j) {
            a[col][j] /= diag;
        }
        b[col] /= diag;
        for (std::size_t r = 0; r < 4; ++r) {
            if (r == col) {
                continue;
            }
            const double factor = a[r][col];
            for (std::size_t j = col; j < 4; ++j) {
                a[r][j] -= factor * a[col][j];
            }
            b[r] -= factor * b[col];
        }
    }
    DenseReference ref;
    ref.temperature = b;
    ref.good_energy = dt * g_good * (b[0] - b[1]);
    ref.gasket_energy = dt * g_gasket * (b[2] - b[3]);
    ref.cell_exchange = -ref.good_energy - ref.gasket_energy;
    return ref;
}

Plan parallel_split_plan() {
    Plan p;
    p.grid = {2, 2, 0.2, 0.2, 0.01};
    p.step = 1000;
    p.zones = {{"cell", 0, 1, 0, 2, 3, 3, 1, 300, 400},
               {"case", 1, 2, 0, 2, 12, 12, 1, 300, 400}};
    p.patches = {{"west_lo", Side::west, 0, 1},
                 {"west_hi", Side::west, 1, 2},
                 {"east", Side::east, 0, 2},
                 {"south", Side::south, 0, 2},
                 {"north", Side::north, 0, 2}};
    Seam good;
    good.name = "good";
    good.axis = SeamAxis::x;
    good.line = 1;
    good.begin = 0;
    good.end = 1;
    good.material_a = "cell";
    good.material_b = "case";
    good.resistance = 0.002;
    Seam gasket = good;
    gasket.name = "gasket";
    gasket.begin = 1;
    gasket.end = 2;
    gasket.resistance = 0.02;
    p.seams = {std::move(good), std::move(gasket)};
    p.phases = {{"split", 1000, {0.0, 0.0},
                 {Boundary{BoundaryKind::temperature, 360, 0},
                  Boundary{BoundaryKind::temperature, 290, 0},
                  Boundary{BoundaryKind::temperature, 320, 0},
                  Boundary{}, Boundary{}}}};
    return p;
}

void parallel_segments_match_dense_reference_and_show_opposite_signs() {
    auto p = parallel_split_plan();
    const auto ref = dense_split_reference();
    const auto result = simulate(p);
    const auto& field = result.field;
    for (std::size_t i = 0; i < 4; ++i) {
        near(field[i], ref.temperature[i], 1e-9, "dense reference cell temperature");
    }
    const auto& vouchers = result.history[0].seam_heat;
    check(vouchers.size() == 2, "two seam vouchers");
    near(vouchers[0], ref.good_energy, 1e-9, "good seam energy vs dense reference");
    near(vouchers[1], ref.gasket_energy, 1e-9, "gasket seam energy vs dense reference");
    // The lower strip is driven hot from the cell side; the upper strip is
    // driven hot from the case side, so the two seams exchange opposite signs.
    check(ref.good_energy > 0.1 && ref.gasket_energy < -0.1, "reference has opposite signs");
    check(vouchers[0] > 0.1 && vouchers[1] < -0.1, "simulator keeps opposite seam signs");
    const double gross = std::abs(vouchers[0]) + std::abs(vouchers[1]);
    const double net = std::abs(vouchers[0] + vouchers[1]);
    check(net < 0.5 * gross, "opposite seam totals nearly cancel in the zone ledger");
    const auto& zones = result.history[0].zones;
    near(zones[0].heat.exchange, ref.cell_exchange, 1e-9, "cell zone exchange aggregates both seams");
    near(zones[1].heat.exchange, -ref.cell_exchange, 1e-9, "case zone voucher cancels");
    near(zones[0].heat.exchange + zones[1].heat.exchange, 0.0, 1e-11, "global exchange cancels");
    for (const auto& zone : zones) {
        near(zone.heat.error(), 0.0, 1e-9, "per-zone balance with seam vouchers");
    }
    std::cout << "parallel seam energies J: good=" << vouchers[0]
              << " gasket=" << vouchers[1] << " (dense ref " << ref.good_energy << ' '
              << ref.gasket_energy << ")\n";
}

// ---------------------------------------------------------------------------
// Series chain: cell | joint_a(R1) | pad | joint_b(R2) | case, ny=1 so the
// independent reference is a one-dimensional series resistance network.
// Runs at three x refinements and compares every cell centre temperature and
// both segment energies with the analytic network.
// ---------------------------------------------------------------------------

struct SeriesCase {
    Plan plan;
    std::vector<double> expected; // analytic cell-centre temperatures
    double flux_w{};              // steady chain heat rate, W
    double dt_s{1.0};
};

SeriesCase series_case(std::size_t refinement, double west_t, double east_t) {
    const std::size_t r = refinement;
    const std::size_t n1 = 3 * r, n2 = 2 * r, n3 = 3 * r;
    const std::size_t nx = n1 + n2 + n3;
    constexpr double width = 0.8, height = 0.4, depth = 0.05;
    const double dx = width / static_cast<double>(nx);
    constexpr double k1 = 2.0, k2 = 5.0, k3 = 8.0;
    constexpr double r1 = 0.004, r2 = 0.015;
    const double l1 = n1 * dx, l2 = n2 * dx;
    const double r_area = l1 / k1 + r1 + l2 / k2 + r2 + (n3 * dx) / k3;
    const double qpp = (west_t - east_t) / r_area; // W/m^2 along +x
    const double area = height * depth;
    SeriesCase sc;
    sc.flux_w = qpp * area;
    sc.expected.resize(nx);
    for (std::size_t i = 0; i < nx; ++i) {
        const double xc = (static_cast<double>(i) + 0.5) * dx;
        double r_from_west;
        if (i < n1) {
            r_from_west = xc / k1;
        } else if (i < n1 + n2) {
            r_from_west = l1 / k1 + r1 + (xc - l1) / k2;
        } else {
            r_from_west = l1 / k1 + r1 + l2 / k2 + r2 + (xc - l1 - l2) / k3;
        }
        sc.expected[i] = west_t - qpp * r_from_west;
    }
    Plan& p = sc.plan;
    p.grid = {nx, 1, width, height, depth};
    p.step = 1000;
    p.zones = {{"cell", 0, n1, 0, 1, k1, k1, 1.0, west_t, 400},
               {"pad", n1, n1 + n2, 0, 1, k2, k2, 1.0, west_t, 400},
               {"case", n1 + n2, nx, 0, 1, k3, k3, 1.0, west_t, 400}};
    p.patches = {{"west", Side::west, 0, 1}, {"east", Side::east, 0, 1},
                 {"south", Side::south, 0, nx}, {"north", Side::north, 0, nx}};
    Seam a;
    a.name = "joint_a";
    a.axis = SeamAxis::x;
    a.line = n1;
    a.begin = 0;
    a.end = 1;
    a.material_a = "cell";
    a.material_b = "pad";
    a.resistance = r1;
    Seam b = a;
    b.name = "joint_b";
    b.line = n1 + n2;
    b.material_a = "pad";
    b.material_b = "case";
    b.resistance = r2;
    p.seams = {std::move(a), std::move(b)};
    p.phases = {{"reference", 1000, {0.0, 0.0, 0.0},
                 {Boundary{BoundaryKind::temperature, west_t, 0},
                  Boundary{BoundaryKind::temperature, east_t, 0},
                  Boundary{}, Boundary{}}}};
    validate_plan(p);
    return sc;
}

// Drive one real backward-Euler ledger step starting from the independent
// steady profile; the solver/ledger code under test is the production path.
PhaseSummary drive_reference_step(Plan& p, const std::vector<double>& initial) {
    const auto mesh = build_mesh(p);
    const auto loads = build_loads(p, mesh, 0);
    auto phase = open_phase(p, mesh, 0, initial);
    auto result = advance_field(mesh, loads, initial, p.step);
    record_step(p, mesh, loads, p.step, initial, result, phase);
    validate_completed_phase(p, 0, phase);
    check(result.temperatures.size() == initial.size(), "field size");
    return phase;
}

void series_refinement_matches_analytic_reference() {
    double worst_temp_error = 0.0;
    double worst_energy_error = 0.0;
    for (std::size_t r = 1; r <= 4; r *= 2) {
        auto sc = series_case(r, 360.0, 300.0);
        const auto mesh = build_mesh(sc.plan);
        const auto loads = build_loads(sc.plan, mesh, 0);
        auto phase = open_phase(sc.plan, mesh, 0, sc.expected);
        auto result = advance_field(mesh, loads, sc.expected, sc.plan.step);
        record_step(sc.plan, mesh, loads, sc.plan.step, sc.expected, result, phase);
        validate_completed_phase(sc.plan, 0, phase);

        double max_err = 0.0;
        double rms = 0.0;
        for (std::size_t i = 0; i < sc.expected.size(); ++i) {
            const double err = std::abs(result.temperatures[i] - sc.expected[i]);
            max_err = std::max(max_err, err);
            rms += err * err;
        }
        rms = std::sqrt(rms / sc.expected.size());
        worst_temp_error = std::max(worst_temp_error, max_err);
        const double expected_energy = sc.flux_w * sc.dt_s;
        check(phase.seam_heat.size() == 2, "series has two seam vouchers");
        for (double voucher : phase.seam_heat) {
            check(voucher > 0, "forward gradient gives positive seam exchange");
            const double rel = std::abs(voucher - expected_energy) / expected_energy;
            worst_energy_error = std::max(worst_energy_error, rel);
            near(voucher, expected_energy, 1e-7 * expected_energy + 1e-10,
                 "segment energy vs independent series reference");
        }
        std::cout << "series r=" << r << " nx=" << sc.plan.grid.nx
                  << " maxTerr=" << max_err << " rmsTerr=" << rms
                  << " seamE=" << phase.seam_heat[0] << ' ' << phase.seam_heat[1]
                  << " refE=" << expected_energy << '\n';
        check(max_err < 1e-6, "cell temperatures match analytic network under refinement");
    }
    check(worst_energy_error < 1e-7, "seam energies stay accurate under refinement");
    std::cout << "worst reference errors: temperature " << worst_temp_error
              << " K, seam energy relative " << worst_energy_error << '\n';
}

void gradient_reversal_flips_exchange_sign() {
    auto forward = series_case(2, 360.0, 300.0);
    auto reversed = series_case(2, 300.0, 360.0);
    auto fphase = drive_reference_step(forward.plan, forward.expected);
    auto rphase = drive_reference_step(reversed.plan, reversed.expected);
    check(fphase.seam_heat[0] > 0 && fphase.seam_heat[1] > 0, "forward signs positive");
    check(rphase.seam_heat[0] < 0 && rphase.seam_heat[1] < 0, "reversed signs negative");
    for (std::size_t s = 0; s < 2; ++s) {
        near(rphase.seam_heat[s], -fphase.seam_heat[s],
             1e-9 * std::abs(fphase.seam_heat[s]) + 1e-12,
             "gradient reversal is antisymmetric");
    }
    // The reversed analytic profile is exactly the complement about 330 K.
    for (std::size_t i = 0; i < forward.expected.size(); ++i) {
        near(reversed.expected[i], 660.0 - forward.expected[i], 1e-12,
             "reversed reference symmetry");
    }
    std::cout << "reversal vouchers forward=" << fphase.seam_heat[0] << ' '
              << fphase.seam_heat[1] << " reversed=" << rphase.seam_heat[0] << ' '
              << rphase.seam_heat[1] << '\n';
}

// ---------------------------------------------------------------------------
// Zero added resistance must reproduce the unmarked-interface behaviour exactly
// while still emitting the seam voucher and the two-sided zone identity.
// ---------------------------------------------------------------------------

void zero_resistance_seam_matches_unmarked_behavior() {
    auto marked = parallel_split_plan();
    for (auto& seam : marked.seams) {
        seam.resistance = 0.0;
    }
    auto marked_state = simulate(marked);

    auto plain = parallel_split_plan();
    plain.seams.clear();
    auto plain_state = simulate(plain);
    check(marked_state.field == plain_state.field, "R=0 seam leaves the field unchanged");
    for (std::size_t z = 0; z < plain_state.history[0].zones.size(); ++z) {
        check(marked_state.history[0].zones[z].heat.exchange ==
                  plain_state.history[0].zones[z].heat.exchange,
              "R=0 seam leaves zone exchange unchanged");
    }
    // Each seam is the only cross-zone contact on its row... (the y contacts are
    // intra-zone), so the cell-zone exchange is exactly minus the sum of the two
    // declared cell->case vouchers.
    const double vouchers = marked_state.history[0].seam_heat[0] +
                           marked_state.history[0].seam_heat[1];
    near(marked_state.history[0].zones[0].heat.exchange, -vouchers, 1e-12,
         "seam vouchers reconcile with the material zone ledger");
    near(marked_state.history[0].zones[1].heat.exchange, vouchers, 1e-12,
         "opposite zone voucher cancels the seam");
}

// ---------------------------------------------------------------------------
// Reports and checkpoint history survive stop/resume; seam rows are present in
// the checkpoint and the seam report is byte-identical after continuation.
// ---------------------------------------------------------------------------

const std::string seam_cycle_text = R"(
thermal-plan 1
mesh 8 2 0.8 0.4 0.05
step 1000
zone cell 0 4 0 2 2 2 1 330 400
zone case 4 8 0 2 8 8 1 330 400
seam joint_a cell case 0 1 0.004
seam joint_b case cell 1 2 0.015
patch west west 0 2
patch east east 0 2
patch south south 0 8
patch north north 0 8
phase first 1000
power cell 0
power case 0
edge west temperature 360
edge east temperature 300
edge south insulated
edge north insulated
end
phase second 1000
power cell 0
power case 0
edge west temperature 350
edge east temperature 310
edge south insulated
edge north insulated
end
)";

std::string seam_checkpoint(const Plan& p, const ReplayState& state) {
    std::ostringstream out;
    write_checkpoint(out, p, state);
    return out.str();
}

ReplayState seam_restore(const Plan& p, const Mesh& mesh, const std::string& data) {
    std::istringstream in(data);
    return read_checkpoint(in, p, mesh);
}

void seam_report_and_history_survive_resume() {
    auto p = parse(seam_cycle_text);
    check(p.seams[1].direction_sign == -1, "reversed-order seam keeps its direction");
    const auto mesh = build_mesh(p);

    auto direct = start(p);
    replay_until(p, mesh, direct, 2);

    auto partial = start(p);
    replay_until(p, mesh, partial, find_stop(p, "first"));
    check(partial.next_phase == 1 && partial.history[0].seam_heat.size() == 2,
          "committed phase carries seam vouchers");
    const auto bytes = seam_checkpoint(p, partial);
    check(bytes.find("\nseam ") != std::string::npos, "checkpoint stores seam vouchers");

    auto loaded = seam_restore(p, mesh, bytes);
    check(loaded.history[0].seam_heat == partial.history[0].seam_heat,
          "historical seam vouchers round-trip exactly");
    replay_until(p, mesh, loaded, 2);

    check(seam_checkpoint(p, loaded) == seam_checkpoint(p, direct),
          "resumed seam run reproduces the uninterrupted checkpoint");
    std::ostringstream direct_report, resumed_report;
    write_seam_report(direct_report, p, direct);
    write_seam_report(resumed_report, p, loaded);
    check(resumed_report.str() == direct_report.str(),
          "seams.csv is identical after resume");
    check(direct_report.str().find("first,joint_a,") != std::string::npos &&
              direct_report.str().find("second,joint_b,") != std::string::npos,
          "every phase/seam combination is reported");
    // The reversed-order seam reports along case -> cell even though the
    // physical coordinate flow is cell -> case.
    const auto& first_rows = direct.history[0].seam_heat;
    check(first_rows[0] > 0 && first_rows[1] < 0,
          "declared direction makes the reversed-order voucher signed oppositely");

    // A seam-less plan still emits a header-only seams report.
    auto plain = uniform(2, 1);
    auto plain_state = simulate(plain);
    std::ostringstream header_only;
    write_seam_report(header_only, plain, plain_state);
    const std::string expected_header =
        "phase,seam,axis,line,face_start,face_end,material_a,material_b,direction,"
        "contact_R_m2K_W,exchange_a_to_b_J,into_material_a_J,into_material_b_J\n";
    check(header_only.str() == expected_header, "empty seam report is header only");
}

// ---------------------------------------------------------------------------
// Horizontal (y-normal) seam path: a pure vertical series chain with one
// derived material-pair seam spanning the single x column.
// ---------------------------------------------------------------------------

void horizontal_seam_uses_y_axis_path() {
    const std::string text = R"(
thermal-plan 1
mesh 1 2 0.2 0.4 0.05
step 1000
zone bottom 0 1 0 1 2 2 1 300 400
zone top 0 1 1 2 8 8 1 300 400
seam hjoint bottom top 0 1 0.01
patch west west 0 2
patch east east 0 2
patch south south 0 1
patch north north 0 1
phase v 1000
power bottom 0
power top 0
edge west insulated
edge east insulated
edge south temperature 360
edge north temperature 300
end
)";
    auto p = parse(text);
    check(p.seams[0].axis == SeamAxis::y, "derived horizontal seam axis");
    check(p.seams[0].line == 1 && p.seams[0].direction_sign == 1,
          "horizontal edge line and bottom->top direction");

    // Independent vertical series network: dy=0.2, area dx*depth=0.01 m^2.
    constexpr double dy = 0.2;
    const double area = 0.2 * 0.05;
    constexpr double kb = 2.0, kt = 8.0, r_contact = 0.01;
    const double r_area = dy / kb + r_contact + dy / kt;  // Lb/kb + R + Lt/kt
    const double qpp = (360.0 - 300.0) / r_area;
    const double q_watts = qpp * area;
    // Cell centres at y=0.1 (bottom) and y=0.3 (top).
    const std::vector<double> expected = {
        360.0 - qpp * ((dy / 2) / kb),
        360.0 - qpp * (dy / kb + r_contact + (dy / 2) / kt)};
    auto phase = drive_reference_step(p, expected);
    near(phase.seam_heat[0], q_watts, 1e-8 * q_watts + 1e-10,
         "horizontal seam energy vs vertical series reference");

    // Full replay from the declared uniform initial field keeps the sign and
    // the one-seam/one-zone exchange identity.
    auto state = simulate(p);
    const auto& vouchers = state.history[0].seam_heat;
    check(vouchers.size() == 1 && vouchers[0] > 0.0, "horizontal seam reports positive upward flow");
    near(state.history[0].zones[0].heat.exchange, -vouchers[0], 1e-11,
         "bottom zone voucher cancels the horizontal seam");
    near(state.history[0].zones[1].heat.exchange, vouchers[0], 1e-11,
         "top zone voucher cancels the horizontal seam");
    std::cout << "horizontal seam energy J: " << phase.seam_heat[0]
              << " reference " << q_watts << '\n';
}

} // namespace

int main() {
    return fixture::run([] {
        seam_declarations_resolve_and_report_direction();
        seam_rejection_cases();
        parallel_segments_match_dense_reference_and_show_opposite_signs();
        series_refinement_matches_analytic_reference();
        gradient_reversal_flips_exchange_sign();
        horizontal_seam_uses_y_axis_path();
        zero_resistance_seam_matches_unmarked_behavior();
        seam_report_and_history_survive_resume();
    });
}
