#include "aviator/surface.hpp"
#include "aviator/flow_field.hpp"
#include "aviator/wall.hpp"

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

} // namespace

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
    const auto &geometry = grid.geometry();
    if (!grid.wall())
        return loads;
    double length = 0;
    const double radius = geometry.cylinder()->radius();
    const auto centre = geometry.cylinder()->centre();
    const Vec2 missing{unavailable, unavailable};
    for (std::size_t k = 0; k < geometry.surface().size();
         ++k)
    {
        const auto &arc = geometry.surface()[k];
        const auto n = arc.normal;
        const Vec2 tangent{-n.y, n.x};
        const double half_angle =
            arc.length / loads.diameter;
        const auto point = [&] (double a)
        {
            return Vec2{centre.x + radius * std::cos(a),
                        centre.y + radius * std::sin(a)};
        };
        SurfaceSample sample{
            .centre = arc.centre,
            .centroid = arc.centroid,
            .start = point(arc.angle - half_angle),
            .end = point(arc.angle + half_angle),
            .normal = n,
            .length = arc.length,
            .angle = arc.angle,
            .fluid_cell = arc.cell,
            .pressure = unavailable,
            .shear = unavailable,
            .pressure_traction = missing,
            .viscous_traction = missing,
            .total_traction = missing};
        length += arc.length;
        const Vec2 discrete_pressure =
            scale(arc.normal_integral, -pressure[arc.cell]);
        loads.discrete_pressure_force =
            add(loads.discrete_pressure_force,
                discrete_pressure);
        if (!wall_force.empty())
            loads.discrete_viscous_force =
                add(loads.discrete_viscous_force,
                    wall_force[k]);
        if (const auto p =
                grid.wall()->pressure(k, pressure))
        {
            // Integrate the affine local pressure over the
            // arc analytically.
            const double gn =
                p->gradient.x * n.x + p->gradient.y * n.y;
            const double gt = p->gradient.x * tangent.x +
                              p->gradient.y * tangent.y;
            const double normal_weight =
                radius * (half_angle +
                          .5 * std::sin(2 * half_angle));
            const double tangent_weight =
                arc.length - normal_weight;
            const double normal_shift =
                normal_weight -
                2 * radius * std::sin(half_angle);
            const Vec2 force = add(
                scale(arc.normal_integral, -p->value),
                add(scale(n, -radius * normal_shift * gn),
                    scale(tangent,
                          -radius * tangent_weight * gt))
            );
            sample.pressure_supported = true;
            sample.pressure = p->value;
            sample.pressure_traction =
                scale(force, 1 / arc.length);
            loads.pressure_force =
                add(loads.pressure_force, force);
            loads.pressure_coverage += arc.length;
        }
        if (const auto g = grid.wall()->gradient(k,
                                                 arc.centre,
                                                 velocity))
        {
            sample.viscous_supported = true;
            sample.viscous_traction =
                viscous_traction(*g, n, config.viscosity);
            sample.shear =
                tangent.x * sample.viscous_traction.x +
                tangent.y * sample.viscous_traction.y;
            loads.viscous_force =
                add(loads.viscous_force,
                    scale(sample.viscous_traction,
                          arc.length));
            loads.viscous_coverage += arc.length;
        }
        if (sample.pressure_supported &&
            sample.viscous_supported)
            sample.total_traction =
                add(sample.pressure_traction,
                    sample.viscous_traction);
        loads.samples.push_back(sample);
    }
    if (wall_force.empty())
        loads.discrete_viscous_force = missing;
    if (loads.pressure_coverage < length)
        loads.pressure_force = missing;
    if (loads.viscous_coverage < length)
        loads.viscous_force = missing;
    if (length > 0)
    {
        loads.pressure_coverage /= length;
        loads.viscous_coverage /= length;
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
        if (scale_force > 0 && std::isfinite(scale_force) &&
            std::isfinite(loads.total_force.x) &&
            std::isfinite(loads.total_force.y))
            loads.coefficients =
                scale(loads.total_force, 1 / scale_force);
    }
    return loads;
}
} // namespace aviator
