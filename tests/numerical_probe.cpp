#include "aviator/solver.hpp"
#include "check.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <numbers>

using namespace aviator;

namespace
{
void write (
    const Velocity &velocity
)
{
    for (const auto &component : velocity)
    {
        for (const auto value : component)
            std::cout << value << ' ';
        std::cout << '\n';
    }
}

void translate (
    int n
)
{
    const auto wrap = [n] (int i)
    { return (i % n + n) % n; };
    const double theta = 2 * std::numbers::pi / n;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
        {
            const auto source = numerical::departure(
                {double(i), double(j)}, {0.35, -0.6}, 1
            );
            std::cout
                << numerical::bilinear(
                       source,
                       [&] (int x, int y)
                       {
                           return std::sin(theta *
                                           (wrap(x) +
                                            2 * wrap(y)));
                       }
                   )
                << ' ';
        }
}

void diffuse ()
{
    const Grid grid{
        Occupancy(GridLayout({14, 11}, {2, 1.375}))};
    auto velocity = grid.make_velocity();
    auto output = grid.make_velocity();
    const auto &faces = grid.faces(horizontal);
    for (int j = 0; j < 11; ++j)
        for (int i = 1; i < 14; ++i)
            velocity[horizontal][faces.index(i, j)] =
                std::sin(std::numbers::pi * i / 14) *
                std::sin(std::numbers::pi * (j + 0.5) / 11);
    numerical::diffuse(grid, velocity, 0.00015, output);
    write(output);
}

void manufactured_pressure ()
{
    constexpr int nx = 12;
    constexpr int ny = 10;
    constexpr double dx = 0.2;
    constexpr double dy = 0.3;
    constexpr double dt_over_density = 0.04;
    constexpr double pi = std::numbers::pi;
    const Grid grid{Occupancy(
        GridLayout({nx, ny}, {nx * dx, ny * dy})
    )};
    auto velocity = grid.make_velocity();
    const auto &u = grid.faces(horizontal);
    const auto &v = grid.faces(vertical);
    for (int j = 0; j < ny; ++j)
        for (int i = 1; i < nx; ++i)
            velocity[horizontal][u.index(i, j)] =
                -2 * dt_over_density / dx *
                std::sin(pi * i / nx) *
                std::sin(pi / (2 * nx)) *
                std::cos(2 * pi * (j + 0.5) / ny);
    for (int j = 1; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            velocity[vertical][v.index(i, j)] =
                -2 * dt_over_density / dy *
                std::cos(pi * (i + 0.5) / nx) *
                std::sin(2 * pi * j / ny) *
                std::sin(pi / ny);
    PressureProjection projection(grid);
    const auto report =
        projection.apply(velocity, dt_over_density, 100);
    check(report.converged && report.after.maximum_abs <=
                                  report.tolerance_per_s,
          "manufactured gradient is removed");
    write(velocity);
    std::vector<double> pressure(grid.layout().cells());
    projection.add_correction(pressure);
    for (const double value : pressure)
        std::cout << value << ' ';
    std::cout << '\n';
}

void seam_transport ()
{
    Boundary boundary;
    boundary.periodic_x = boundary.periodic_y = true;
    const Grid grid(Occupancy(GridLayout({37, 12},
                                         {3.7, 1.2})),
                    boundary);
    auto velocity = grid.make_velocity();
    auto output = grid.make_velocity();
    std::ranges::fill(velocity[horizontal], 0.4);
    const auto &v = grid.faces(vertical);
    for (int j = 0; j < v.extent.height; ++j)
        for (int i = 0; i < v.extent.width; ++i)
            velocity[vertical][v.index(i, j)] =
                0.12 * std::sin(2 * std::numbers::pi *
                                (i + 0.5) / v.extent.width);
    numerical::advect(grid, velocity, 0.08, output);
    write(output);
}

void boundary_projection (
    bool channel, Preconditioner method
)
{
    constexpr int nx = 27, ny = 13;
    constexpr double dx = 0.1, dy = 0.07, factor = 0.02;
    const GridLayout layout({nx, ny}, {nx * dx, ny * dy});
    Boundary boundary;
    boundary.channel = channel;
    boundary.periodic_x = boundary.periodic_y = !channel;
    boundary.inlet_mean = 0;
    const Grid grid{Occupancy(layout), boundary};
    auto velocity = grid.make_velocity();
    const auto p = [&] (int i, int j)
    {
        if (channel)
            return 1 - (i + 0.5) / nx;
        return std::cos(2 * std::numbers::pi * (i + 0.5) /
                        nx) *
               std::sin(2 * std::numbers::pi * (j + 0.5) /
                        ny);
    };
    for (const auto component : {horizontal, vertical})
    {
        const auto &face = grid.faces(component);
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto role = face.role(i, j);
                if (role == FaceRole::interior ||
                    role == FaceRole::periodic)
                    velocity[component][face.index(i, j)] =
                        factor *
                        (p(i, j) -
                         p(i - (component == horizontal),
                           j - (component == vertical))) /
                        (component == horizontal ? dx : dy);
                else if (role == FaceRole::outlet)
                    velocity[component][face.index(i, j)] =
                        -factor * p(i - 1, j) * 2 / dx;
            }
    }
    PressureProjection projection(grid, method);
    const auto report =
        projection.apply(velocity, factor, 500);
    check(report.converged && report.after.maximum_abs <=
                                  report.tolerance_per_s,
          "mixed boundary or periodic pressure projection");
    write(velocity);
    std::vector<double> pressure(layout.cells());
    projection.add_correction(pressure);
    for (const double value : pressure)
        std::cout << value << ' ';
    std::cout << '\n';
}

void reject_blocked_channel ()
{
    const GridLayout layout({5, 4}, {5, 4});
    std::vector<std::uint8_t> mask(layout.cells(), 0);
    for (int j = 0; j < 4; ++j)
        mask[layout.cell(2, j)] = 1;
    Boundary boundary;
    boundary.channel = true;
    const Grid grid(Occupancy(layout, mask), boundary);
    bool rejected = false;
    try
    {
        const PressureProjection projection(
            grid, Preconditioner::multigrid
        );
    }
    catch (const ConfigurationError &error)
    {
        rejected = std::string_view(error.what())
                       .find("has no pressure outlet") !=
                   std::string_view::npos;
    }
    check(rejected,
          "inlet-fed component with no outlet must be "
          "rejected");
    std::cout << "Disconnected inlet region rejected\n";
}

void project_mask (
    Preconditioner method = Preconditioner::jacobi
)
{
    const GridLayout layout({7, 6}, {3.5, 1.8});
    std::vector<std::uint8_t> mask(layout.cells());
    for (int j = 0; j < 6; ++j)
        mask[layout.cell(3, j)] = 1;
    mask[layout.cell(1, 2)] = 1;
    const Grid grid{Occupancy(layout, mask)};
    auto velocity = grid.make_velocity();
    for (const auto component : {horizontal, vertical})
    {
        const auto &faces = grid.faces(component);
        for (std::size_t i = 0; i < faces.roles.size(); ++i)
            if (faces.roles[i] != FaceRole::wall)
                velocity[component][i] =
                    std::sin(0.71 * i +
                             static_cast<int>(component)) *
                    0.15;
    }
    write(velocity);
    PressureProjection projection(grid, method);
    const auto report =
        projection.apply(velocity, 0.025, 100);
    check(report.converged && report.iterations > 0,
          "masked projection");
    write(velocity);
    std::vector<double> pressure(layout.cells());
    projection.add_correction(pressure);
    for (const double value : pressure)
        std::cout << value << ' ';
    std::cout << '\n';
}

void failed_step ()
{
    Configuration config;
    config.cylinder = false;
    config.pressure_iterations = 1;
    Solver solver(Occupancy(GridLayout(config.grid,
                                       config.domain)),
                  config);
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
          "failed timestep preserves the accepted state");
    std::cout << "Failed step preserves fields and time\n";
}
} // namespace

int main (
    int argc, char **argv
)
{
    check(argc == 2, "one probe name");
    const std::string name = argv[1];
    std::cout << std::setprecision(17);
    if (name == "periodic16")
        translate(16);
    else if (name == "periodic32")
        translate(32);
    else if (name == "diffusion")
        diffuse();
    else if (name == "manufactured")
        manufactured_pressure();
    else if (name == "projection")
        project_mask();
    else if (name == "projection-multigrid")
        project_mask(Preconditioner::multigrid);
    else if (name == "seam-transport")
        seam_transport();
    else if (name == "channel-jacobi")
        boundary_projection(true, Preconditioner::jacobi);
    else if (name == "channel-multigrid")
        boundary_projection(true,
                            Preconditioner::multigrid);
    else if (name == "seam-jacobi")
        boundary_projection(false, Preconditioner::jacobi);
    else if (name == "seam-multigrid")
        boundary_projection(false,
                            Preconditioner::multigrid);
    else if (name == "blocked-channel")
        reject_blocked_channel();
    else if (name == "failed-step")
        failed_step();
    else
        return 2;
}
