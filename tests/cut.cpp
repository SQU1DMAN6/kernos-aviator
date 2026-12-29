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

void check_dual_closure (
    const CutGeometry &geometry
)
{
    const CutFluxes fluxes(geometry);
    for (int axis : {0, 1})
    {
        std::vector<Vec2> net(
            geometry.dual(axis).group_volume.size()
        );
        for (const auto &link : fluxes.links(axis))
        {
            if (link.minus >= 0)
                (link.normal_axis == 0
                     ? net[link.minus].x
                     : net[link.minus].y) += link.length;
            if (link.plus >= 0)
                (link.normal_axis == 0
                     ? net[link.plus].x
                     : net[link.plus].y) -= link.length;
        }
        for (const auto &arc : geometry.surface())
        {
            net[arc.dual[axis]].x -= arc.normal_integral.x;
            net[arc.dual[axis]].y -= arc.normal_integral.y;
        }
        for (const auto v : net)
            check(std::hypot(v.x, v.y) < 2e-13,
                  "geometric dual boundary closure");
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
            check_dual_closure(cut);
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
    const Grid grid(whole);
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
    Solver solver(config);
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
    check(std::abs(loads.discrete_viscous_force.x *
                       config.dt +
                   coupled.obstacle_viscous.x) < 1e-15 &&
              std::abs(loads.discrete_viscous_force.y *
                           config.dt +
                       coupled.obstacle_viscous.y) < 1e-15,
          "exported wall force matches accepted momentum "
          "reaction");
}

void surface (
    const CutGeometry &whole, const Configuration &config
)
{
    {
        const Grid surface_grid(whole);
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

    double previous = 0;
    for (const int n : {160, 320, 640})
    {
        const GridLayout layout({n, n / 4}, config.domain);
        const Grid grid(layout, {}, whole.cylinder());
        auto u = grid.make_velocity();
        const auto circle = *whole.cylinder();
        for (const auto axis : {horizontal, vertical})
            for (std::size_t i = 0; i < u[axis].size(); ++i)
            {
                const auto p =
                    grid.geometry().face_point(axis, i);
                const Vec2 x{p.x - circle.centre().x,
                             p.y - circle.centre().y};
                const double r = std::hypot(x.x, x.y);
                if (r <= circle.radius())
                    continue;
                const double c = x.x / r, s = x.y / r,
                             radial = r - circle.radius();
                // Streamfunction -0.5 (r-R)^2 (1+0.4
                // sin(theta)).
                const double normal =
                    -.2 * radial * radial * c / r;
                const double tangent =
                    radial * (1 + .4 * s);
                u[axis][i] = axis == horizontal
                                 ? normal * c - tangent * s
                                 : normal * s + tangent * c;
            }
        std::vector<double> pressure(layout.cells());
        for (int j = 0; j < n / 4; ++j)
            for (int i = 0; i < n; ++i)
            {
                const auto p = layout.centre(i, j);
                pressure[layout.cell(i, j)] =
                    2 * p.x - 3 * p.y;
            }
        const auto measured =
            measure_surface(grid, u, pressure, {}, config);
        const double area = std::numbers::pi *
                            config.radius * config.radius;
        const double px =
            std::hypot(measured.pressure_force.x + 2 * area,
                       measured.pressure_force.y -
                           3 * area);
        const double exact = -.4 * config.viscosity *
                             std::numbers::pi *
                             config.radius;
        const double error =
            std::hypot(measured.viscous_force.x - exact,
                       measured.viscous_force.y);
        double shear_error = 0;
        for (const auto &sample : measured.samples)
            shear_error +=
                sample.length *
                std::pow(sample.shear -
                             config.viscosity *
                                 (1 + .4 * sample.normal.y),
                         2);
        shear_error =
            std::sqrt(shear_error / (2 * std::numbers::pi *
                                     config.radius));
        std::cout << n
                  << " cells: affine pressure force error "
                  << px << " N/m, manufactured stress RMS "
                  << shear_error
                  << " Pa, viscous resultant error "
                  << error << " N/m, observed order "
                  << (previous ? std::log2(previous / error)
                               : 0)
                  << '\n';
        check(px < 2e-12 &&
                  measured.viscous_coverage == 1 &&
                  measured.pressure_coverage == 1,
              "affine pressure integral and wall coverage");
        check(!previous || error < previous,
              "manufactured curved-wall viscous resultant "
              "converges");
        previous = error;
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
    config.preconditioner = Preconditioner::multigrid;
    const CutGeometry whole(
        GridLayout(config.grid, config.domain),
        Circle(config.centre, config.radius),
        config.boundary
    );
    if (stage == "all" || stage == "predictor")
        predictor(whole);
    if (stage == "all" || stage == "coupling")
        coupling(whole, config);
    if (stage == "all" || stage == "surface")
        surface(whole, config);
}
