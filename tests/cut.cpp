#include "aviator/surface.hpp"
#include "check.hpp"

#include <cmath>
#include <iostream>
#include <numbers>
#include <numeric>

using namespace aviator;

void check_fluxes (
    const CutGeometry &g
)
{
    const auto [nx, ny] = g.layout().extent();
    const auto fluxes = CutFluxes(g);
    Velocity u;
    for (int axis : {0, 1})
    {
        const auto &faces = g.faces(axis);
        u[axis].resize(faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i)
            if (faces[i].length > 0)
                u[axis][i] =
                    0.3 + std::sin(i * 0.287 + axis);
    }
    for (int axis : {0, 1})
    {
        const auto &d = g.dual(axis);
        std::vector<double> actual(d.volume.size()),
            target(actual.size());
        double boundary = 0;
        for (const auto &edge : fluxes.links(axis))
        {
            const double q = edge.flux(u);
            if (edge.minus >= 0)
                actual[edge.minus] += q;
            else
                boundary -= q;
            if (edge.plus >= 0)
                actual[edge.plus] -= q;
            else
                boundary += q;
        }
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
                const auto k = g.half_index(i, j, 0);
                const double volume = d.piece_volume[k] +
                                      d.piece_volume[k + 1];
                const double q =
                    fluxes.cell_balance(u, i, j);
                for (const auto h : {0, 1})
                    if (const int owner =
                            d.piece_owner[k + h];
                        owner >= 0)
                        target[owner] +=
                            q * d.piece_volume[k + h] /
                            volume;
            }
        for (std::size_t k = 0; k < actual.size(); ++k)
            check(std::abs(actual[k] - target[k]) < 1e-12,
                  "dual flux commuting balance");
        check(std::abs(std::accumulate(actual.begin(),
                                       actual.end(),
                                       0.0) -
                       boundary) < 1e-12,
              "interior dual fluxes cancel");
    }
}

void geometry (
    bool fluxes
)
{
    constexpr double radius = 0.2;
    const double area =
        16 - std::numbers::pi * radius * radius;
    for (const int n : {160, 320, 640})
        for (const double height : {1.0, 0.9})
        {
            const GridLayout layout({n, n / 4}, {8, 2});
            const CutGeometry cut(
                layout, Circle({2, height}, radius)
            );
            if (fluxes)
            {
                check_fluxes(cut);
                std::cout
                    << n << " x " << n / 4
                    << " centre y=" << height
                    << ": primal and dual fluxes balance\n";
                continue;
            }
            std::vector<Vec2> cell_normals(layout.cells());
            double perimeter = 0;
            Vec2 closure{};
            for (const auto &arc : cut.surface())
            {
                check(
                    arc.length > 0 && arc.dual[0] >= 0 &&
                        arc.dual[1] >= 0,
                    "positive arc and connected dual owners"
                );
                check(std::abs(std::hypot(arc.normal.x,
                                          arc.normal.y) -
                               1) < 1e-14,
                      "unit wall normal");
                perimeter += arc.length;
                closure.x += arc.normal_integral.x;
                closure.y += arc.normal_integral.y;
                cell_normals[arc.cell].x +=
                    arc.normal_integral.x;
                cell_normals[arc.cell].y +=
                    arc.normal_integral.y;
            }
            check(std::abs(perimeter -
                           2 * std::numbers::pi * radius) <
                      1e-13,
                  "arc length");
            check(std::hypot(closure.x, closure.y) < 1e-13,
                  "closed circle co-normal");
            const auto sum = [] (const auto &values)
            {
                return std::accumulate(values.begin(),
                                       values.end(),
                                       0.0);
            };
            check(std::abs(sum(cut.volume()) - area) <
                      5e-11,
                  "analytic disk area");
            for (int axis : {0, 1})
            {
                const auto &d = cut.dual(axis);
                check(std::abs(sum(d.volume) - area) <
                          5e-11,
                      "dual fluid area");
                check(std::abs(sum(d.group_volume) -
                               sum(d.volume)) < 5e-11,
                      "fragment attachment conserves area");
            }
            for (int j = 0; j < n / 4; ++j)
                for (int i = 0; i < n; ++i)
                {
                    const auto normal =
                        cell_normals[layout.cell(i, j)];
                    const auto &u = cut.dual(0);
                    const auto &v = cut.dual(1);
                    check(
                        std::abs(
                            normal.x -
                            (cut.faces(0)[u.index(i + 1, j)]
                                 .length -
                             cut.faces(0)[u.index(i, j)]
                                 .length)
                        ) < 1e-13 &&
                            std::abs(
                                normal.y -
                                (cut.faces(
                                        1
                                 )[v.index(i, j + 1)]
                                     .length -
                                 cut.faces(1)[v.index(i, j)]
                                     .length)
                            ) < 1e-13,
                        "per-cell boundary closure at "
                        "circular cuts"
                    );
                }
            std::cout << n << " x " << n / 4
                      << " centre y=" << height << ": "
                      << cut.surface().size()
                      << " arcs, area and local normal "
                         "closure verified\n";
        }
    if (!fluxes)
    {
        const CutGeometry cut(GridLayout({24, 24}, {3, 3}),
                              Circle({1.5, 1.5}, 0.25));
        const auto tangent = cut.aperture(0, 1.75, 1, 2);
        check(
            tangent.length == 1,
            "zero-width tangent leaves the aperture open"
        );
    }
}

void predictor (
    const CutGeometry &whole
)
{
    CutMomentum momentum(whole);
    Velocity velocity, output;
    std::vector<Vec2> wall;
    for (const int axis : {0, 1})
    {
        velocity[axis].resize(
            whole.dual(axis).volume.size()
        );
        for (std::size_t i = 0; i < velocity[axis].size();
             ++i)
            if (whole.dual(axis).group_volume[i] > 0)
                velocity[axis][i] = axis == 0 ? 0.4 : 0;
    }
    const auto report = momentum.predict(
        velocity, 1, .008, .02, output, wall
    );
    check(report.obstacle_viscous.x < 0 &&
              std::abs(report.defect.x) <
                  report.residual_bound.x,
          "friction slows fluid and closes discrete "
          "predictor momentum");
    double wall_x = 0;
    for (const auto &sample : wall)
        wall_x += sample.x;
    check(std::abs(report.obstacle_viscous.x +
                   .02 * wall_x) < 1e-15,
          "wall traction equals the predictor reaction");
    std::cout << "Implicit momentum predictor: "
              << report.sweeps << " sweeps, impulse defect "
              << report.defect.x << ", bound "
              << report.residual_bound.x << '\n';
}

void coupling (
    const CutGeometry &whole, const Configuration &config
)
{
    const Grid grid(whole.occupancy(),
                    Boundary{.channel = true},
                    &whole);
    for (const auto method : {Preconditioner::jacobi,
                              Preconditioner::multigrid})
    {
        auto gradient = grid.make_velocity();
        std::vector<double> exact(grid.layout().cells());
        for (int j = 0; j < 40; ++j)
            for (int i = 0; i < 160; ++i)
                if (grid.fluid(i, j))
                    exact[grid.layout().cell(i, j)] =
                        (160 - i - .5) / 160 *
                        std::cos(j * .12);
        PressureProjection projection(grid, method);
        projection.subtract_gradient(gradient, exact, -.01);
        const auto projected =
            projection.apply(gradient, .01, 4000);
        check(projected.converged &&
                  projected.after.maximum_abs < 1e-7,
              "manufactured cut projection");
        std::vector<double> recovered(exact.size());
        projection.add_correction(recovered);
        double max_error = 0;
        for (std::size_t i = 0; i < exact.size(); ++i)
            max_error =
                std::max(max_error,
                         std::abs(exact[i] - recovered[i]));
        check(max_error < 2e-6,
              "recover manufactured relative pressure");
        std::cout << "Weighted projection "
                  << projected.iterations
                  << " iterations, pressure error "
                  << max_error << ", divergence "
                  << projected.after.maximum_abs << '\n';
    }
    Solver solver(Occupancy(whole.layout()), config);
    solver.initialise(config.initial_velocity);
    for (int i = 0; i < 6; ++i)
    {
        solver.advance();
        const auto &b = *solver.report().momentum;
        check(solver.report().accepted &&
                  std::abs(b.defect.x) <=
                      b.residual_bound.x &&
                  std::abs(b.defect.y) <=
                      b.residual_bound.y,
              "coupled conservation and acceptance");
    }
    const auto &coupled = *solver.report().momentum;
    std::cout << "Coupled impulse defect "
              << coupled.defect.x << ' ' << coupled.defect.y
              << ", bounds " << coupled.residual_bound.x
              << ' ' << coupled.residual_bound.y << '\n';
    const auto loads = measure_surface(solver, config);
    check(loads.viscous_force.x > 0,
          "positive nonzero viscous load");
    check(std::abs(loads.viscous_force.x * config.dt +
                   coupled.obstacle_viscous.x) < 1e-15 &&
              std::abs(loads.viscous_force.y * config.dt +
                       coupled.obstacle_viscous.y) < 1e-15,
          "exported wall force matches accepted momentum "
          "reaction");
}

void surface (
    const CutGeometry &whole, const Configuration &config
)
{
    for (const bool cut_cell : {false, true})
    {
        const Grid surface_grid(
            cut_cell
                ? whole.occupancy()
                : project(whole.cylinder(), whole.layout()),
            config.boundary,
            cut_cell ? &whole : nullptr
        );
        auto at_rest = surface_grid.make_velocity();
        std::vector<double> p(whole.layout().cells(), 3);
        const auto constant = measure_surface(
            surface_grid, at_rest, p, {}, config
        );
        check(std::hypot(constant.total_force.x,
                         constant.total_force.y) < 1e-13,
              "constant pressure on a closed numerical "
              "surface gives zero net load");
        check(
            constant.viscous_force.x == 0 &&
                constant.viscous_force.y == 0,
            "zero velocity gives zero viscous contribution"
        );
    }

    double previous_error = 1;
    for (const int n : {40, 80, 160, 320})
    {
        const GridLayout layout({n, n / 4}, config.domain);
        const CutGeometry cut_surface(layout,
                                      whole.cylinder());
        const Grid surface_grid(cut_surface.occupancy(),
                                config.boundary,
                                &cut_surface);
        auto at_rest = surface_grid.make_velocity();
        std::vector<double> p(layout.cells());
        for (int j = 0; j < n / 4; ++j)
            for (int i = 0; i < n; ++i)
            {
                const auto point = layout.centre(i, j);
                p[layout.cell(i, j)] =
                    2 * point.x - 3 * point.y;
            }
        std::vector<Vec2> reactions;
        for (const auto &arc : cut_surface.surface())
        {
            constexpr double distance = .013;
            // A tangential linear profile yields 3 Pa
            // shear.
            const Vec2 v{-arc.normal.y * distance * 150,
                         arc.normal.x * distance * 150};
            const auto traction =
                no_slip_shear(v, arc.normal, .02, distance);
            check(std::abs(traction.x + 3 * arc.normal.y) <
                          1e-13 &&
                      std::abs(traction.y -
                               3 * arc.normal.x) < 1e-13,
                  "linear tangential gradient produces "
                  "Newtonian wall shear");
            reactions.push_back(
                {-3 * arc.normal_integral.y,
                 3 * arc.normal_integral.x}
            );
        }
        const auto measured = measure_surface(
            surface_grid, at_rest, p, reactions, config
        );
        check(measured.pressure_force.x < 0 &&
                  measured.pressure_force.y > 0,
              "pressure force opposes pressure gradient");
        const double disk_area = std::numbers::pi *
                                 config.radius *
                                 config.radius;
        const double error = std::hypot(
            measured.pressure_force.x + 2 * disk_area,
            measured.pressure_force.y - 3 * disk_area
        );
        check(
            error < previous_error,
            "linear pressure surface integration converges"
        );
        previous_error = error;
        for (const auto &sample : measured.samples)
        {
            const double half_angle =
                sample.length / measured.diameter;
            check(
                std::abs(sample.shear -
                         3 * std::sin(half_angle) /
                             half_angle) < 1e-12,
                "manufactured arc-averaged viscous traction"
            );
        }
        check(
            std::hypot(measured.viscous_force.x,
                       measured.viscous_force.y) < 1e-13 &&
                std::hypot(measured.total_force.x -
                               measured.pressure_force.x,
                           measured.total_force.y -
                               measured.pressure_force.y) <
                    1e-13,
            "uniform azimuthal shear is recoverable and "
            "gives zero net load"
        );
        std::cout
            << n << " x " << n / 4
            << " linear pressure force error " << error
            << " N/m, exact 3 Pa manufactured shear\n";
    }
}

int main (
    int argc, char **argv
)
{
    const std::string_view stage =
        argc > 1 ? argv[1] : "all";
    check(stage == "all" || stage == "geometry" ||
              stage == "flux" || stage == "predictor" ||
              stage == "coupling" || stage == "surface",
          "known cut-cell test stage");
    if (stage == "all" || stage == "geometry")
        geometry(false);
    if (stage == "all" || stage == "flux")
        geometry(true);
    Configuration config;
    config.grid = {160, 40};
    config.domain = {8, 2};
    config.centre = {2, 1};
    config.radius = .2;
    config.dt = .00125;
    config.boundary.channel = true;
    config.geometry = GeometryModel::cut_cell;
    config.preconditioner = Preconditioner::multigrid;
    const CutGeometry whole(
        GridLayout(config.grid, config.domain),
        Circle(config.centre, config.radius)
    );
    if (stage == "all" || stage == "predictor")
        predictor(whole);
    if (stage == "all" || stage == "coupling")
        coupling(whole, config);
    if (stage == "all" || stage == "surface")
        surface(whole, config);
}
