#pragma once

#include "aviator/solver.hpp"

#include <span>

namespace aviator
{
struct SurfaceSample
{
    Vec2 centre, centroid, start, end, normal;
    double length, angle;
    int fluid_cell;
    double pressure, shear{};
    Vec2 pressure_traction, viscous_traction,
        total_traction;
    bool pressure_supported{}, viscous_supported{};
};

struct SurfaceLoads
{
    std::vector<SurfaceSample> samples;
    Vec2 pressure_force, viscous_force, total_force;
    Vec2 discrete_pressure_force, discrete_viscous_force;
    double pressure_coverage{}, viscous_coverage{};
    double diameter{};
    std::optional<double> reference_speed, dynamic_pressure;
    std::optional<Vec2> coefficients;
};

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
