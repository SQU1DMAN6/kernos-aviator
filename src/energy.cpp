#include "aviator/energy.hpp"

namespace aviator
{
EnergyBudget::EnergyBudget (
    const Grid &grid, const Configuration &config
)
    : grid_(grid), density_(config.density),
      viscosity_(config.viscosity), dt_(config.dt)
{
    if (grid_.cut_geometry())
        return;
    const auto [nx, ny] = grid.layout().extent();
    const auto [dx, dy] = grid.layout().spacing();
    for (const auto axis : {horizontal, vertical})
        volume_[axis].resize(grid.faces(axis).roles.size());
    // Each component covers the cell through its two
    // distinct half-cells. A periodic seam accumulates both
    // halves into its canonical face.
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (grid.fluid(i, j))
                for (const auto axis :
                     {horizontal, vertical})
                {
                    const auto &f = grid.faces(axis);
                    volume_[axis][f.index(i, j)] +=
                        .5 * dx * dy;
                    volume_[axis][f.index(
                        i + (axis == horizontal),
                        j + (axis == vertical)
                    )] += .5 * dx * dy;
                }
}

EnergySample EnergyBudget::measure (
    const Velocity &velocity,
    std::span<const double> pressure,
    const FlowField &field
) const
{
    EnergySample result;
    const auto *cut = grid_.cut_geometry();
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
            cut ? cut->dual(axis).group_volume
                : volume_[axis];
        for (std::size_t k = 0; k < volume.size(); ++k)
            square += static_cast<long double>(volume[k]) *
                      velocity[axis][k] * velocity[axis][k];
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
            const double area =
                cut ? cut->volume()[cell] : dx * dy;
            fluid_area += area;
            const double shear = field.cross_strain()[cell];
            if (!std::isfinite(shear))
                continue;
            const double dudx = (ux[u.index(i + 1, j)] -
                                 ux[u.index(i, j)]) /
                                dx;
            const double dvdy = (vy[v.index(i, j + 1)] -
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
        result.backflow_power = 0;
        return result;
    }

    for (int j = 0; j < ny; ++j)
    {
        const auto aperture = [&] (std::size_t f)
        {
            return cut ? cut->faces(horizontal)[f].length
                       : dy;
        };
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
    if (cut || result.backflow == 0)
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
        const auto resolved = [] (const EnergySample &s)
        {
            return s.inlet - s.outlet + s.pressure +
                   s.stationary_wall - s.dissipation;
        };
        current.rate =
            (current.stored - previous_->stored) / dt_;
        current.resolved_residual =
            current.rate -
            .5 * (resolved(current) + resolved(*previous_));
        current.work = solver.report().operator_work;
        if (current.work)
        {
            const auto &w = *current.work;
            current.work_defect =
                current.rate - (w.advection + w.viscosity +
                                w.constraint + w.pressure);
            current.work_bound =
                w.row_bound +
                2048 *
                    std::numeric_limits<double>::epsilon() *
                    ((current.stored + previous_->stored) /
                         dt_ +
                     std::abs(w.advection) +
                     std::abs(w.viscosity) +
                     std::abs(w.constraint) +
                     std::abs(w.pressure));
        }
    }
    previous_ = current;
}

std::size_t EnergyBudget::memory_bytes () const
{
    return (volume_[0].capacity() + volume_[1].capacity()) *
           sizeof(double);
}
} // namespace aviator
