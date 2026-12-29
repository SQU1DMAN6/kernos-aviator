#include "aviator/solver.hpp"
#include "check.hpp"

#include <algorithm>
#include <iostream>

using namespace aviator;

namespace
{
void pressure (
    bool channel,
    bool curved,
    bool periodic,
    Preconditioner method
)
{
    const GridLayout layout({60, 24}, {5, 2});
    Boundary boundary{.channel = channel,
                      .periodic_x = periodic,
                      .periodic_y = periodic};
    const auto circle =
        curved
            ? std::make_optional<Circle>(Vec2{2, .9}, .23)
            : std::nullopt;
    const Grid grid(layout, boundary, circle);
    auto velocity = grid.make_velocity();
    auto trial = grid.make_velocity();
    const auto p = [&] (int i, int j)
    {
        const auto [x, y] = grid.cell_coordinates(i, j);
        const auto point = layout.centre(x, y);
        return channel
                   ? 5 - point.x
                   : (periodic
                          ? std::sin(2 * std::acos(-1.) *
                                     point.x / 5) *
                                std::cos(std::acos(-1.) *
                                         point.y)
                          : point.x * point.x -
                                point.y * point.x +
                                point.y * point.y);
    };
    constexpr double dt = .015;
    for (const auto axis : {horizontal, vertical})
    {
        const auto &f = grid.faces(axis);
        const auto &g = grid.geometry();
        for (int j = 0; j < f.extent.height; ++j)
            for (int i = 0; i < f.extent.width; ++i)
                if (const auto role = f.role(i, j);
                    role != FaceRole::wall &&
                    role != FaceRole::inlet)
                {
                    const auto face = f.index(i, j);
                    const double left =
                        p(i - (axis == horizontal),
                          j - (axis == vertical));
                    const double right =
                        role == FaceRole::outlet ? 0
                                                 : p(i, j);
                    trial[axis][face] =
                        dt * g.faces(axis)[face].length *
                        (right - left) /
                        g.dual(axis).group_volume[face];
                }
    }
    PressureProjection projection(grid, method);
    const auto result = projection.apply(trial, dt, 3000);
    check(result.converged &&
              result.before.maximum_abs > 1e-3 &&
              result.after.maximum_abs <=
                  result.tolerance_per_s,
          "projection removes manufactured divergence");
    std::vector<double> recovered(layout.cells());
    projection.add_correction(recovered);
    double mean = 0, sum = 0;
    for (int j = 0; j < 24; ++j)
        for (int i = 0; i < 60; ++i)
            if (grid.fluid(i, j))
            {
                mean += p(i, j);
                ++sum;
            }
    mean = channel ? 0 : mean / sum;
    double maximum = 0;
    for (int j = 0; j < 24; ++j)
        for (int i = 0; i < 60; ++i)
            if (grid.fluid(i, j))
                maximum = std::max(
                    maximum,
                    std::abs(recovered[layout.cell(i, j)] -
                             (p(i, j) - mean))
                );
    check(maximum < 2e-6,
          "manufactured pressure is recovered, up to the "
          "region gauge");
    std::ranges::fill(recovered, 3.);
    projection.subtract_gradient(velocity, recovered, dt);
    if (!channel)
        for (const auto &field : velocity)
            check(std::ranges::all_of(field,
                                      [] (double x)
                                      { return x == 0; }),
                  "constant pressure has zero gradient");
    std::cout << "Pressure recovery channel=" << channel
              << " curved=" << curved
              << " periodic=" << periodic << " multigrid="
              << (method == Preconditioner::multigrid)
              << " pressure error " << maximum
              << " Pa, local divergence "
              << result.after.maximum_abs
              << " 1/s, algebraic residual "
              << result.final_residual_pa_m2 << " Pa/m2\n";
}

void component_gauges ()
{
    const std::array<PressureRow, 5> graph{
        {{{1, 0, 0, 0}, 1, 0},
         {{0, 1, 1, 1}, 1, 0},
         {{3, 2, 2, 2}, .5, 1},
         {{2, 3, 3, 3}, 1, 0},
         {{4, 4, 4, 4}, 0, 0}}};
    const std::array<std::uint8_t, 5> active{1, 1, 1, 1, 1};
    const std::array<std::uint8_t, 5> fed{0, 0, 0, 1, 0};
    PressureRegions regions(graph, active, fed);
    std::array<double, 5> pressure{2, 4, 6, 8, 11};
    regions.remove_component_means(pressure);
    check(pressure == std::array{-1., 1., 6., 8., 0.},
          "independent unanchored pressure gauges");
    bool rejected = false;
    try
    {
        const PressureRegions unsupported(
            graph,
            active,
            std::array<std::uint8_t, 5>{1, 0, 0, 1, 0}
        );
    }
    catch (const ConfigurationError &)
    {
        rejected = true;
    }
    check(rejected, "inlet component must have an anchor");
    std::cout << "Disconnected pressure regions retain "
                 "independent gauges and reject an "
                 "unanchored inlet\n";
}

void rejected_step ()
{
    Configuration config;
    config.cylinder = false;
    config.pressure_iterations = 1;
    Solver solver(config);
    solver.initialise(config.initial_velocity);
    const auto initial = solver.velocity();
    bool failed = false;
    try
    {
        solver.advance();
    }
    catch (const NumericalError &)
    {
        failed = true;
    }
    check(failed && solver.steps() == 0 &&
              solver.time() == 0 &&
              solver.velocity() == initial &&
              !solver.report().accepted,
          "rejected pressure step is transactional");
    std::cout << "Rejected pressure solve preserves "
                 "accepted fields and time\n";
}
} // namespace

int main ()
{
    for (const auto method : {Preconditioner::jacobi,
                              Preconditioner::multigrid})
    {
        pressure(true, false, false, method);
        pressure(true, true, false, method);
        pressure(false, true, false, method);
        pressure(false, true, true, method);
    }
    component_gauges();
    rejected_step();
}
