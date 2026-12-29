#include "aviator/energy.hpp"

namespace aviator
{
EnergyBudget::EnergyBudget (
    const Grid &grid, const Configuration &config
)
    : grid_(grid), density_(config.density),
      viscosity_(config.viscosity),
      body_force_(config.body_force)
{
}

EnergySample EnergyBudget::measure (
    const Velocity &velocity,
    std::span<const double> pressure,
    const FlowField &field
) const
{
    EnergySample result;
    const auto &geometry = grid_.geometry();
    const auto &layout = grid_.layout();
    const auto [nx, ny] = layout.extent();
    const auto [dx, dy] = layout.spacing();
    const auto &u = grid_.faces(horizontal);
    const auto &v = grid_.faces(vertical);
    const auto &ux = velocity[horizontal],
               &vy = velocity[vertical];
    long double square = 0;
    for (const auto axis : {horizontal, vertical})
    {
        const auto &volume =
            geometry.dual(axis).group_volume;
        const double acceleration = axis == horizontal
                                        ? body_force_.x
                                        : body_force_.y;
        for (std::size_t k = 0; k < volume.size(); ++k)
        {
            square += static_cast<long double>(volume[k]) *
                      velocity[axis][k] * velocity[axis][k];
            result.body += density_ * volume[k] *
                           acceleration * velocity[axis][k];
        }
    }
    result.stored =
        static_cast<double>(.5 * density_ * square);

    double fluid_area = 0, covered_area = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            if (!grid_.fluid(i, j))
                continue;
            const auto cell = layout.cell(i, j);
            const double area = geometry.volume()[cell];
            fluid_area += area;
            const double shear = field.cross_strain()[cell];
            if (!std::isfinite(shear))
                continue;
            const bool wall =
                field.support()[cell] ==
                GradientSupport::wall_reconstructed;
            const double dudx =
                wall ? field.wall_normal_strain()[cell].x
                     : (ux[u.index(i + 1, j)] -
                        ux[u.index(i, j)]) /
                           dx;
            const double dvdy =
                wall ? field.wall_normal_strain()[cell].y
                     : (vy[v.index(i, j + 1)] -
                        vy[v.index(i, j)]) /
                           dy;
            result.dissipation +=
                viscosity_ * area *
                (2 * (dudx * dudx + dvdy * dvdy) +
                 shear * shear);
            covered_area += area;
        }
    result.coverage = covered_area / fluid_area;

    if (!grid_.boundary().channel)
    {
        result.prescribed = 0;
        const double top = grid_.boundary().top_wall_speed;
        if (top != 0)
            for (int i = 0; i < u.extent.width; ++i)
            {
                const double width =
                    (!u.periodic_x &&
                     (i == 0 || i == u.extent.width - 1))
                        ? dx / 2
                        : dx;
                result.prescribed +=
                    viscosity_ * width *
                    (top - ux[u.index(i, ny - 1)]) * top /
                    (dy / 2);
            }
        result.backflow_power = 0;
        return result;
    }

    for (int j = 0; j < ny; ++j)
    {
        const auto aperture = [&] (std::size_t f)
        { return geometry.faces(horizontal)[f].length; };
        if (u.role(0, j) == FaceRole::inlet)
        {
            const auto f = u.index(0, j);
            const double q = aperture(f) * ux[f];
            result.inlet +=
                .5 * density_ * q * ux[f] *
                ux[f]; // Inlet tangential velocity is
                       // prescribed zero.
            result.pressure +=
                pressure[layout.cell(0, j)] * q;
        }
        if (u.role(nx, j) == FaceRole::outlet)
        {
            const auto f = u.index(nx, j);
            const double q = aperture(f) * ux[f];
            const double tangent =
                .5 * (vy[v.index(nx - 1, j)] +
                      vy[v.index(nx - 1, j + 1)]);
            if (q >= 0)
                result.outlet +=
                    .5 * density_ * q *
                    (ux[f] * ux[f] + tangent * tangent);
            else
                result.backflow -= q;
            // The relative outlet pressure is zero.
        }
    }
    if (result.backflow == 0)
        result.backflow_power = 0;
    return result;
}

void EnergyBudget::accepted (
    const Solver &solver, const FlowField &field
)
{
    auto current = measure(solver.velocity(),
                           solver.pressure(),
                           field);
    if (previous_)
    {
        const double dt = solver.last_timestep();
        const auto resolved = [] (const EnergySample &s)
        {
            return s.inlet - s.outlet + s.pressure +
                   s.stationary_wall + s.body +
                   (std::isfinite(s.prescribed)
                        ? s.prescribed
                        : 0) -
                   s.dissipation;
        };
        current.rate =
            (current.stored - previous_->stored) / dt;
        current.resolved_residual =
            current.rate -
            .5 * (resolved(current) + resolved(*previous_));
        current.work = solver.report().operator_work;
        if (current.work)
        {
            const auto &w = *current.work;
            current.work_defect =
                current.rate -
                (w.advection + w.viscosity + w.constraint +
                 w.pressure + w.body);
            current.work_bound =
                w.row_bound +
                2048 *
                    std::numeric_limits<double>::epsilon() *
                    ((current.stored + previous_->stored) /
                         dt +
                     std::abs(w.advection) +
                     std::abs(w.viscosity) +
                     std::abs(w.constraint) +
                     std::abs(w.body) +
                     std::abs(w.pressure));
        }
    }
    previous_ = current;
}

} // namespace aviator
