#include "aviator/surface.hpp"

#include <numbers>

namespace aviator
{
namespace
{
Vec2 add (
    Vec2 a, Vec2 b
)
{
    return {a.x + b.x, a.y + b.y};
}

Vec2 scale (
    Vec2 a, double b
)
{
    return {a.x * b, a.y * b};
}

void accumulate (
    SurfaceLoads &loads,
    SurfaceSample sample,
    Vec2 normal_integral,
    Vec2 viscous_force
)
{
    const Vec2 p_force =
        scale(normal_integral, -sample.pressure);
    sample.pressure_traction =
        scale(p_force, 1 / sample.length);
    sample.viscous_traction =
        scale(viscous_force, 1 / sample.length);
    sample.total_traction = add(sample.pressure_traction,
                                sample.viscous_traction);
    sample.shear =
        -sample.normal.y * sample.viscous_traction.x +
        sample.normal.x * sample.viscous_traction.y;
    loads.pressure_force =
        add(loads.pressure_force, p_force);
    loads.viscous_force =
        add(loads.viscous_force, viscous_force);
    loads.samples.push_back(sample);
}
} // namespace

Vec2 no_slip_shear (
    Vec2 velocity,
    Vec2 normal,
    double viscosity,
    double normal_distance
)
{
    // For a no-slip impermeable wall, the tangential
    // gradient vanishes there. The tangential part of the
    // symmetric Newtonian stress is mu * d(u_t)/dn.
    const Vec2 tangent{-normal.y, normal.x};
    return scale(tangent,
                 viscosity / normal_distance *
                     (tangent.x * velocity.x +
                      tangent.y * velocity.y));
}

SurfaceLoads measure_surface (
    const Grid &grid,
    const Velocity &velocity,
    std::span<const double> pressure,
    std::span<const Vec2> wall_force,
    const Configuration &config
)
{
    SurfaceLoads loads{};
    if (!config.cylinder)
        return loads;
    loads.diameter = 2 * config.radius;
    if (const auto *cut = grid.cut_geometry())
    {
        for (std::size_t k = 0; k < cut->surface().size();
             ++k)
        {
            const auto &arc = cut->surface()[k];
            const double half_angle =
                arc.length / loads.diameter;
            const auto point = [&] (double angle)
            {
                return Vec2{
                    config.centre.x +
                        config.radius * std::cos(angle),
                    config.centre.y +
                        config.radius * std::sin(angle)};
            };
            accumulate(
                loads,
                {.centre = arc.centre,
                 .start = point(arc.angle - half_angle),
                 .end = point(arc.angle + half_angle),
                 .normal = arc.normal,
                 .length = arc.length,
                 .angle = arc.angle,
                 .fluid_cell = arc.cell,
                 .pressure = pressure[arc.cell],
                 .pressure_traction = {},
                 .viscous_traction = {},
                 .total_traction = {}},
                arc.normal_integral,
                wall_force.empty() ? Vec2{} : wall_force[k]
            );
        }
    }
    else
    {
        const auto &layout = grid.layout();
        const auto [nx, ny] = layout.extent();
        const auto [dx, dy] = layout.spacing();
        constexpr std::array directions{std::array{1, 0},
                                        std::array{-1, 0},
                                        std::array{0, 1},
                                        std::array{0, -1}};
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
                if (grid.occupancy().fluid(i, j))
                    continue;
                for (const auto [di, dj] : directions)
                {
                    const int x = i + di, y = j + dj;
                    if (!grid.fluid(x, y))
                        continue;
                    const auto cell = layout.cell(x, y);
                    const double length = di != 0 ? dy : dx;
                    const double distance =
                        .5 * (di != 0 ? dx : dy);
                    const Vec2 normal{
                        static_cast<double>(di),
                        static_cast<double>(dj)};
                    const Vec2 centre{
                        (i + .5 + .5 * di) * dx,
                        (j + .5 + .5 * dj) * dy};
                    const Vec2 edge{-normal.y * length / 2,
                                    normal.x * length / 2};
                    double angle = std::atan2(
                        centre.y - config.centre.y,
                        centre.x - config.centre.x
                    );
                    if (angle < 0)
                        angle += 2 * std::numbers::pi;
                    accumulate(loads,
                               {.centre = centre,
                                .start =
                                    add(centre,
                                        scale(edge, -1)),
                                .end = add(centre, edge),
                                .normal = normal,
                                .length = length,
                                .angle = angle,
                                .fluid_cell =
                                    static_cast<int>(cell),
                                .pressure = pressure[cell],
                                .pressure_traction = {},
                                .viscous_traction = {},
                                .total_traction = {}},
                               scale(normal, length),
                               scale(no_slip_shear(
                                         grid.cell_velocity(
                                             velocity, x, y
                                         ),
                                         normal,
                                         config.viscosity,
                                         distance
                                     ),
                                     length));
                }
            }
    }
    loads.total_force =
        add(loads.pressure_force, loads.viscous_force);
    if (config.boundary.channel)
    {
        loads.reference_speed = config.boundary.inlet_mean;
        loads.dynamic_pressure =
            .5 * config.density *
            config.boundary.inlet_mean *
            config.boundary.inlet_mean;
        const double scale_force =
            *loads.dynamic_pressure * loads.diameter;
        if (scale_force > 0 && std::isfinite(scale_force))
            loads.coefficients =
                scale(loads.total_force, 1 / scale_force);
    }
    return loads;
}
} // namespace aviator
