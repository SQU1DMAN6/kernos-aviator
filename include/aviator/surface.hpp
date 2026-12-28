#pragma once

#include "aviator/solver.hpp"

#include <span>

namespace aviator
{
struct SurfaceSample
{
    Vec2 centre, start, end, normal;
    double length, angle;
    int fluid_cell;
    double pressure, shear{};
    Vec2 pressure_traction, viscous_traction,
        total_traction;
};

struct SurfaceLoads
{
    std::vector<SurfaceSample> samples;
    Vec2 pressure_force, viscous_force, total_force;
    double diameter{};
    std::optional<double> reference_speed, dynamic_pressure;
    std::optional<Vec2> coefficients;
};

// Returns the tangential traction on a stationary,
// impermeable wall from two velocity samples separated by
// the supplied normal distance.
Vec2 no_slip_shear (Vec2 velocity,
                    Vec2 normal,
                    double viscosity,
                    double normal_distance);

SurfaceLoads
measure_surface (const Grid &grid,
                 const Velocity &velocity,
                 std::span<const double> pressure,
                 std::span<const Vec2> wall_force,
                 const Configuration &config);

inline SurfaceLoads measure_surface (
    const Solver &solver, const Configuration &config
)
{
    return measure_surface(solver.grid(),
                           solver.velocity(),
                           solver.pressure(),
                           solver.wall_force(),
                           config);
}
} // namespace aviator
