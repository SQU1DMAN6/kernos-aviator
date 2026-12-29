#include "aviator/cut_geometry.hpp"
#include "aviator/energy.hpp"
#include "aviator/flow_field.hpp"
#include "aviator/probes.hpp"
#include "check.hpp"

#include <algorithm>
#include <iostream>
#include <numbers>

using namespace aviator;

template <class Field>
Velocity manufacture (
    const Grid &grid, Field field
)
{
    auto velocity = grid.make_velocity();
    const auto spacing = grid.layout().spacing();
    for (const auto axis : {horizontal, vertical})
    {
        const auto &face = grid.faces(axis);
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto value =
                    field((i + face.offset.x) * spacing.x,
                          (j + face.offset.y) * spacing.y);
                velocity[axis][face.index(i, j)] =
                    axis == horizontal ? value.x : value.y;
            }
    }
    return velocity;
}

int main ()
{
    const GridLayout layout({80, 40}, {4, 2});
    const auto circle = Circle({1.25, .93}, .24);
    const CutGeometry cut(layout, circle);
    for (const int mode : {0, 2})
    {
        const Grid grid(layout,
                        Boundary{.channel = mode == 2},
                        mode == 2
                            ? std::make_optional(circle)
                            : std::nullopt);
        FlowField field(grid);
        for (const double rotation : {0., 2., -2.})
        {
            const auto velocity =
                manufacture(grid,
                            [&] (double x, double y)
                            {
                                return Vec2{
                                    .4 - rotation * y,
                                    .1 + rotation * x};
                            });
            field.calculate(velocity);
            std::size_t covered = 0;
            for (std::size_t c = 0;
                 c < field.support().size();
                 ++c)
                if (field.support()[c] ==
                    GradientSupport::interior)
                {
                    check(
                        std::abs(field.vorticity()[c] -
                                 2 * rotation) < 2e-13,
                        "interior rotation and translation"
                    );
                    ++covered;
                }
            check(covered > 2500 &&
                      covered < layout.cells(),
                  "supported interior and wall collar");
        }
        field.calculate(manufacture(
            grid,
            [] (double, double y) { return Vec2{3 * y, 0}; }
        ));
        check(std::abs(
                  field.vorticity()[layout.cell(50, 21)] + 3
              ) < 1e-13,
              "linear shear sign");
        check(!field.supported(0, 10), "outer wall collar");
        if (mode)
            check(!field.supported(25, 18),
                  "solid cell exclusion");
        if (mode == 2)
        {
            int partial = 0;
            for (int j = 0; j < 40; ++j)
                for (int i = 0; i < 80; ++i)
                    if (const double a =
                            cut.volume()[layout.cell(i, j)];
                        a > 0 && a < .0024999)
                    {
                        ++partial;
                        check(
                            !field.supported(i, j),
                            "cut partial cell unavailable"
                        );
                    }
            check(partial > 0,
                  "cut fixture contains partial cells");
        }
        std::cout << "Manufactured translation, shear and "
                     "rotation passed in geometry "
                  << mode << '\n';
    }
    for (const bool cut_cell : {true})
    {
        const Grid grid(layout,
                        Boundary{.channel = true},
                        circle);
        Configuration config;
        config.probes = {{.id = "exact",
                          .label = {},
                          .position = {2.025, 1.025}},
                         {.id = "interpolated",
                          .label = {},
                          .position = {2.083, 1.017}},
                         {.id = "edge",
                          .label = {},
                          .position = {4, .61}},
                         {.id = "outside",
                          .label = {},
                          .position = {4.1, 1}},
                         {.id = "solid",
                          .label = {},
                          .position = circle.centre()},
                         {.id = "near",
                          .label = {},
                          .position = {1.49, .955}},
                         {.id = "disabled",
                          .label = {},
                          .position = {2, 1},
                          .enabled = false}};
        const auto velocity = manufacture(
            grid,
            [] (double x, double y)
            { return Vec2{2 * y + x, 3 * x - y}; }
        );
        std::vector<double> pressure(layout.cells());
        for (int j = 0; j < 40; ++j)
            for (int i = 0; i < 80; ++i)
            {
                const auto p = layout.centre(i, j);
                pressure[layout.cell(i, j)] = p.x - 2 * p.y;
            }
        FlowField field(grid);
        field.calculate(velocity);
        Probes probes(grid, config, field);
        probes.measure(velocity,
                       pressure,
                       field.vorticity());
        for (int sample = 0; sample < 2; ++sample)
        {
            const auto &m = probes.samples()[sample];
            const auto p =
                probes.locations()[sample].position;
            check(m.status == ProbeStatus::valid &&
                      std::abs(m.u - (2 * p.y + p.x)) <
                          1e-13 &&
                      std::abs(m.v - (3 * p.x - p.y)) <
                          1e-13 &&
                      std::abs(m.pressure -
                               (p.x - 2 * p.y)) < 1e-13 &&
                      std::abs(m.vorticity - 1) < 1e-13,
                  "exact and interpolated MAC probes");
        }
        const auto s = probes.samples();
        check(s[2].status ==
                      ProbeStatus::insufficient_support &&
                  s[3].status ==
                      ProbeStatus::outside_domain &&
                  s[4].status ==
                      ProbeStatus::inside_solid &&
                  s[5].status != ProbeStatus::valid &&
                  s[6].status == ProbeStatus::disabled &&
                  std::isnan(s[6].speed),
              "boundary, outside, solid and disabled probe "
              "states");
        std::cout << "Manufactured probes passed on "
                  << (cut_cell ? "curved cut"
                               : "unobstructed")
                  << " with near-wall state "
                  << probe_status_name(s[5].status) << '\n';
    }
    for (const bool cut_cell : {false, true})
    {
        Configuration config;
        config.domain = {4, 2};
        config.grid = {80, 40};
        config.radius = circle.radius();
        config.centre = circle.centre();
        config.viscosity = .005;
        config.dt = .005;
        config.boundary.channel = true;
        const Grid grid(layout,
                        config.boundary,
                        cut_cell
                            ? std::make_optional(circle)
                            : std::nullopt);
        FlowField field(grid);
        EnergyBudget budget(grid, config);
        const std::vector<double> pressure(layout.cells(),
                                           1.);
        auto velocity = grid.make_velocity();
        field.calculate(velocity);
        auto energy =
            budget.measure(velocity, pressure, field);
        check(energy.stored == 0 && energy.dissipation == 0,
              "stationary fluid energy");
        velocity = manufacture(grid,
                               [] (double, double)
                               { return Vec2{.3, 0}; });
        field.calculate(velocity);
        energy = budget.measure(velocity, pressure, field);
        const double area =
            8 - (cut_cell
                     ? std::numbers::pi * config.radius *
                           config.radius
                     : 0);
        check(std::abs(energy.stored - .5 * area * .09) <
                  2e-13,
              "uniform dual-volume storage");
        check(std::abs(energy.inlet - .027) < 1e-14 &&
                  std::abs(energy.outlet - .027) < 1e-14 &&
                  std::abs(energy.pressure - .6) < 1e-14 &&
                  (cut_cell ? energy.dissipation >= 0
                            : energy.dissipation == 0),
              "uniform boundary flux and relative pressure "
              "work");
        velocity = manufacture(grid,
                               [] (double, double y)
                               { return Vec2{2 * y, 0}; });
        field.calculate(velocity);
        energy = budget.measure(velocity, pressure, field);
        if (!cut_cell)
            check(std::abs(energy.dissipation -
                           4 * config.viscosity *
                               energy.coverage * area) <
                      2e-13,
                  "manufactured shear dissipation on "
                  "Cartesian cells");
        else
            check(std::ranges::find(
                      field.support(),
                      GradientSupport::wall_reconstructed
                  ) != field.support().end(),
                  "curved-wall gradients have labelled "
                  "coverage");
        velocity = manufacture(
            grid,
            [] (double x, double)
            { return Vec2{x == 4 ? -.1 : .3, 0}; }
        );
        field.calculate(velocity);
        energy = budget.measure(velocity, pressure, field);
        check(std::abs(energy.backflow - .2) < 1e-14 &&
                  energy.outlet == 0 &&
                  std::isnan(energy.backflow_power),
              "backflow qualification and outward energy "
              "transport");
        std::cout << "Stored energy, strain, manufactured "
                     "flux and backflow passed on "
                  << (cut_cell ? "curved cut"
                               : "unobstructed")
                  << '\n';
    }
    {
        Configuration config;
        config.cylinder = false;
        config.boundary.periodic_x =
            config.boundary.periodic_y = true;
        const Grid grid(layout, config.boundary);
        FlowField field(grid);
        EnergyBudget budget(grid, config);
        auto velocity = manufacture(
            grid,
            [] (double, double y)
            {
                return Vec2{std::sin(std::numbers::pi * y),
                            0};
            }
        );
        const std::vector<double> pressure(layout.cells(),
                                           0.);
        field.calculate(velocity);
        const auto before =
            budget.measure(velocity, pressure, field);
        auto after = grid.make_velocity();
        CutMomentum momentum(grid.geometry());
        std::vector<Vec2> wall;
        momentum.predict(
            velocity, 1, 1, .0001, after, wall
        );
        field.calculate(after);
        const auto result =
            budget.measure(after, pressure, field);
        const double factor =
            1 / (1 + .0002 *
                         (1 - std::cos(std::numbers::pi *
                                       .05)) /
                         (.05 * .05));
        std::cout << "Periodic decay energy error "
                  << std::abs(result.stored -
                              before.stored * factor *
                                  factor)
                  << " J/m, strain coverage "
                  << result.coverage << '\n';
        check(std::abs(result.stored -
                       before.stored * factor * factor) <
                      2e-11 &&
                  result.stored < before.stored &&
                  result.inlet == 0 && result.outlet == 0 &&
                  result.coverage == 1,
              "closed-periodic energy decay and boundary "
              "exclusion");
        std::cout << "Closed-periodic viscous energy "
                     "decreased from "
                  << before.stored << " to "
                  << result.stored << " J/m\n";
    }
    {
        const GridLayout periodic_layout({8, 8}, {1, 1});
        const Grid grid(periodic_layout,
                        Boundary{.periodic_x = true,
                                 .periodic_y = true});
        Configuration config;
        config.probes = {{.id = "left",
                          .label = {},
                          .position = {0, .41}},
                         {.id = "right",
                          .label = {},
                          .position = {1, .41}}};
        const auto velocity =
            manufacture(grid,
                        [] (double, double)
                        { return Vec2{.25, -.5}; });
        FlowField field(grid);
        field.calculate(velocity);
        Probes probes(grid, config, field);
        probes.measure(
            velocity,
            std::vector<double>(periodic_layout.cells(), 2),
            field.vorticity()
        );
        for (const auto &p : probes.samples())
            check(p.status == ProbeStatus::valid &&
                      p.u == .25 && p.v == -.5 &&
                      p.pressure == 2 && p.vorticity == 0,
                  "canonical seam probe support");
        std::cout
            << "Canonical periodic seam probes agree\n";
    }
    double previous = 0;
    for (const int n : {16, 32, 64, 128})
    {
        const double wave = 2 * std::numbers::pi;
        const GridLayout periodic_layout({n, n}, {1, 1});
        const Grid grid(periodic_layout,
                        Boundary{.periodic_x = true,
                                 .periodic_y = true});
        FlowField field(grid);
        field.calculate(manufacture(
            grid,
            [&] (double, double y)
            { return Vec2{std::sin(wave * y), 0}; }
        ));
        double error = 0;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i)
            {
                const double expected =
                    -wave *
                    std::cos(
                        wave *
                        periodic_layout.centre(i, j).y
                    );
                const double term =
                    field.vorticity()[periodic_layout
                                          .cell(i, j)] -
                    expected;
                error += term * term;
            }
        error = std::sqrt(error / (n * n));
        check(std::isfinite(error) &&
                  (previous == 0 || previous / error > 3.9),
              "periodic curl second-order convergence");
        previous = error;
        std::cout << n
                  << " periodic cells per axis: curl RMS "
                  << error << " 1/s\n";
    }
}
