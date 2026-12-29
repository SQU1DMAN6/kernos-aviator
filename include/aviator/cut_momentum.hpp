#pragma once

#include "aviator/cut_flux.hpp"

namespace aviator
{
struct MomentumBalance
{
    Vec2 change; // Momentum change per unit depth, N s/m
    Vec2 advective, outer_viscous, obstacle_viscous, body,
        constraint, pressure, obstacle_pressure,
        outer_pressure;          // impulses per depth
    Vec2 maximum_row_residual;   // largest free-row rate
                                 // residual, N/m
    Vec2 residual_bound, defect; // impulse per depth
    int sweeps{};
    std::size_t reconstructed_links{};
};

struct OperatorWork
{
    double advection{}, viscosity{}, constraint{},
        pressure{}, row_bound{}, body{};
};

class CutMomentum
{
  public:
    explicit CutMomentum (const CutGeometry &geometry);
    MomentumBalance predict (const Velocity &old,
                             double density,
                             double viscosity,
                             double dt,
                             Velocity &velocity,
                             std::vector<Vec2> &wall_force,
                             OperatorWork *work = nullptr,
                             Vec2 body_force = {});
    Vec2 change (const Velocity &before,
                 const Velocity &after,
                 double density) const;

    double reconstruction_rate (const Velocity &velocity);
    std::size_t memory_bytes () const;

  private:
    struct LinkData
    {
        double positive{}, negative{}, outside_velocity{},
            correction{}, mass_flux{}, diffusion{};
    };
    struct Row
    {
        std::vector<int> links;
        double wall_factor{};
        bool fixed{};
    };
    struct Field
    {
        std::vector<Row> rows;
        std::vector<LinkData> link_data;
        std::vector<std::array<int, 2>> upstream;
        std::vector<double> diagonal, rhs;
        std::vector<Vec2> reconstruction_flux;
    };

    const CutGeometry &geometry_;
    CutFluxes fluxes_;
    std::array<Field, 2> fields_;
    std::vector<Vec2> wall_factor_;
};
} // namespace aviator
