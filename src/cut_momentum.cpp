#include "aviator/cut_momentum.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace aviator
{
CutMomentum::CutMomentum (
    const CutGeometry &geometry
)
    : geometry_(geometry), fluxes_(geometry),
      wall_factor_(geometry.surface().size())
{
    for (int axis : {0, 1})
    {
        const auto &dual = geometry.dual(axis);
        auto &field = fields_[axis];
        field.rows.resize(dual.volume.size());
        field.diagonal.resize(dual.volume.size());
        field.rhs.resize(dual.volume.size());
        const auto &links = fluxes_.links(axis);
        field.link_data.resize(links.size());
        for (int e = 0; e < static_cast<int>(links.size());
             ++e)
        {
            const auto &link = links[e];
            if (link.minus >= 0)
                field.rows[link.minus].links.push_back(e);
            if (link.plus >= 0)
                field.rows[link.plus].links.push_back(e);
        }
        for (int j = 0; j < dual.extent.height; ++j)
            for (int i = 0; i < dual.extent.width; ++i)
                field.rows[dual.index(i, j)].fixed =
                    axis == 0
                        ? i == 0
                        : j == 0 ||
                              j == dual.extent.height - 1;

        const auto [dx, dy] = geometry.layout().spacing();
        const auto [cx, cy] = geometry.cylinder().centre();
        for (std::size_t k = 0;
             k < geometry.surface().size();
             ++k)
        {
            const auto &arc = geometry.surface()[k];
            const auto face = arc.dual[axis];
            if (face < 0)
                throw ConfigurationError(
                    "Surface arc has no connected momentum "
                    "volume"
                );
            const int i = face % dual.extent.width;
            const int j = face / dual.extent.width;
            const auto transverse =
                geometry.faces(axis)[face].centre;
            const Vec2 sample =
                axis == 0 ? Vec2{i * dx, transverse}
                          : Vec2{transverse, j * dy};
            // The no-slip one-sided normal derivative is
            // regularised on sub-grid distances. The same
            // conductance supplies the force and the
            // momentum sink; it vanishes with the grid
            // spacing.
            const double distance =
                std::max(0.2 * std::min(dx, dy),
                         std::hypot(sample.x - cx,
                                    sample.y - cy) -
                             geometry.cylinder().radius());
            const double factor = arc.length / distance;
            field.rows[face].wall_factor += factor;
            (axis == 0 ? wall_factor_[k].x
                       : wall_factor_[k].y) = factor;
        }
    }
}

Vec2 CutMomentum::change (
    const Velocity &before,
    const Velocity &after,
    double density
) const
{
    Vec2 delta{};
    for (int axis : {0, 1})
    {
        long double sum = 0;
        const auto &volume =
            geometry_.dual(axis).group_volume;
        for (std::size_t i = 0; i < volume.size(); ++i)
            sum += static_cast<long double>(volume[i]) *
                   (after[axis][i] - before[axis][i]);
        (axis == 0 ? delta.x : delta.y) =
            static_cast<double>(density * sum);
    }
    return delta;
}

MomentumBalance CutMomentum::predict (
    const Velocity &old,
    double density,
    double viscosity,
    double dt,
    Velocity &velocity,
    std::vector<Vec2> &wall_force,
    OperatorWork *work
)
{
    MomentumBalance report;
    wall_force.resize(geometry_.surface().size());
    for (int axis : {0, 1})
    {
        auto &field = fields_[axis];
        const auto &dual = geometry_.dual(axis);
        const auto &links = fluxes_.links(axis);
        auto &state = velocity[axis];
        state = old[axis];
        for (std::size_t e = 0; e < links.size(); ++e)
        {
            const auto &link = links[e];
            const double mass_flux =
                density * link.flux(old);
            const bool free_gradient =
                link.boundary == CutBoundary::outlet ||
                (link.boundary == CutBoundary::inlet &&
                 axis == 0);
            const double diffusion =
                free_gradient ? 0
                              : viscosity * link.length /
                                    link.distance;
            const double external =
                link.boundary == CutBoundary::inlet &&
                        axis == 0
                    ? old[axis][link.plus]
                    : 0;
            field.link_data[e] = {
                std::max(0.0, mass_flux) + diffusion,
                std::max(0.0, -mass_flux) + diffusion,
                external};
        }

        double velocity_scale = 1;
        for (std::size_t i = 0; i < state.size(); ++i)
        {
            if (dual.group_volume[i] == 0)
                continue;
            velocity_scale = std::max(velocity_scale,
                                      std::abs(state[i]));
            const double storage =
                density * dual.group_volume[i] / dt;
            double diagonal =
                storage +
                viscosity * field.rows[i].wall_factor;
            double rhs = storage * old[axis][i];
            for (const int e : field.rows[i].links)
            {
                const auto &link = links[e];
                const auto &data = field.link_data[e];
                const bool on_minus =
                    link.minus == static_cast<int>(i);
                diagonal += on_minus ? data.positive
                                     : data.negative;
                if ((on_minus ? link.plus : link.minus) < 0)
                    rhs += (on_minus ? data.negative
                                     : data.positive) *
                           data.outside_velocity;
            }
            field.diagonal[i] = diagonal;
            field.rhs[i] = rhs;
        }

        const auto neighbour_rhs = [&] (std::size_t i)
        {
            double rhs = field.rhs[i];
            for (const int e : field.rows[i].links)
            {
                const auto &link = links[e];
                const auto &data = field.link_data[e];
                const bool on_minus =
                    link.minus == static_cast<int>(i);
                const int neighbour =
                    on_minus ? link.plus : link.minus;
                if (neighbour >= 0)
                    rhs += (on_minus ? data.negative
                                     : data.positive) *
                           state[neighbour];
            }
            return rhs;
        };

        const double velocity_tolerance =
            2e-12 * velocity_scale;
        bool converged = false;
        for (int sweep = 1; sweep <= 400; ++sweep)
        {
            double change = 0;
            for (std::size_t i = 0; i < state.size(); ++i)
                if (dual.group_volume[i] > 0 &&
                    !field.rows[i].fixed)
                {
                    const double updated =
                        neighbour_rhs(i) /
                        field.diagonal[i];
                    if (!std::isfinite(updated))
                        throw NumericalError(
                            "Non-finite cut-cell momentum "
                            "predictor"
                        );
                    change = std::max(
                        change, std::abs(updated - state[i])
                    );
                    state[i] = updated;
                }
            if (change <= velocity_tolerance)
            {
                report.sweeps =
                    std::max(report.sweeps, sweep);
                converged = true;
                break;
            }
        }
        if (!converged)
            throw NumericalError(
                "Cut-cell momentum predictor did not "
                "converge"
            );

        const auto midpoint = [&] (int i)
        {
            return i < 0 ? 0.0
                         : .5 * (old[axis][i] + state[i]);
        };
        double budget = 0;
        double largest = 0;
        double constraint = 0;
        double scale = 0;
        for (std::size_t i = 0; i < state.size(); ++i)
            if (dual.group_volume[i] > 0)
            {
                const double lhs =
                    field.diagonal[i] * state[i];
                const double rhs = neighbour_rhs(i);
                const double residual = lhs - rhs;
                scale += std::abs(lhs) + std::abs(rhs);
                if (work)
                {
                    const double power =
                        midpoint(static_cast<int>(i)) *
                        residual;
                    if (field.rows[i].fixed)
                        work->constraint += power;
                    else
                        work->row_bound += std::abs(power);
                }
                if (field.rows[i].fixed)
                    constraint += residual;
                else
                {
                    if (std::abs(residual) >
                        2 * velocity_tolerance *
                            field.diagonal[i])
                        throw NumericalError(
                            "Cut-cell momentum predictor "
                            "row residual exceeded "
                            "tolerance"
                        );
                    largest = std::max(largest,
                                       std::abs(residual));
                    budget += std::abs(residual);
                }
            }

        if (work)
            for (const auto &link : links)
            {
                const double q = density * link.flux(old);
                const bool inlet =
                    link.boundary == CutBoundary::inlet;
                const double exterior =
                    inlet && axis == 0
                        ? old[axis][link.plus]
                        : 0;
                const double left = link.minus < 0
                                        ? exterior
                                        : state[link.minus];
                const double right = link.plus < 0
                                         ? exterior
                                         : state[link.plus];
                const double dual_test =
                    midpoint(link.plus) -
                    midpoint(link.minus);
                work->advection +=
                    dual_test * q * (q >= 0 ? left : right);
                if (link.boundary != CutBoundary::outlet &&
                    !(inlet && axis == 0))
                    work->viscosity +=
                        dual_test * viscosity *
                        link.length / link.distance *
                        (left - right);
            }
        double advective = 0;
        double outer_viscous = 0;
        for (const auto &link : links)
            if (link.boundary != CutBoundary::interior)
            {
                const auto tag = link.boundary;
                const double q = density * link.flux(old);
                const bool entering = link.minus < 0;
                const int inside =
                    entering ? link.plus : link.minus;
                const double outside =
                    tag == CutBoundary::inlet && axis == 0
                        ? old[axis][inside]
                        : 0;
                const double left =
                    entering ? outside : state[inside];
                const double right =
                    entering ? state[inside] : outside;
                const double sign = entering ? 1 : -1;
                advective +=
                    sign * q * (q >= 0 ? left : right);
                if (tag != CutBoundary::outlet &&
                    (tag != CutBoundary::inlet ||
                     axis != 0))
                    outer_viscous +=
                        sign * viscosity * link.length /
                        link.distance * (left - right);
            }
        double obstacle = 0;
        for (std::size_t k = 0;
             k < geometry_.surface().size();
             ++k)
        {
            const double factor = axis == 0
                                      ? wall_factor_[k].x
                                      : wall_factor_[k].y;
            const double force_on_solid =
                viscosity * factor *
                state[geometry_.surface()[k].dual[axis]];
            (axis == 0 ? wall_force[k].x
                       : wall_force[k].y) = force_on_solid;
            obstacle -= force_on_solid;
            if (work)
                work->viscosity -=
                    midpoint(
                        geometry_.surface()[k].dual[axis]
                    ) *
                    force_on_solid;
        }
        (axis == 0 ? report.advective.x
                   : report.advective.y) = advective * dt;
        (axis == 0 ? report.outer_viscous.x
                   : report.outer_viscous.y) =
            outer_viscous * dt;
        (axis == 0 ? report.obstacle_viscous.x
                   : report.obstacle_viscous.y) =
            obstacle * dt;
        (axis == 0 ? report.constraint.x
                   : report.constraint.y) = constraint * dt;
        (axis == 0 ? report.maximum_row_residual.x
                   : report.maximum_row_residual.y) =
            largest;
        (axis == 0 ? report.residual_bound.x
                   : report.residual_bound.y) =
            dt *
            (budget +
             128 * std::numeric_limits<double>::epsilon() *
                 scale);
    }

    report.change = change(old, velocity, density);
    report.defect = {
        report.change.x -
            (report.advective.x + report.outer_viscous.x +
             report.obstacle_viscous.x +
             report.constraint.x),
        report.change.y -
            (report.advective.y + report.outer_viscous.y +
             report.obstacle_viscous.y +
             report.constraint.y)};
    if (std::abs(report.defect.x) >
            report.residual_bound.x ||
        std::abs(report.defect.y) > report.residual_bound.y)
        throw NumericalError("Cut-cell momentum predictor "
                             "impulse did not close");
    return report;
}
std::size_t CutMomentum::memory_bytes () const
{
    std::size_t bytes =
        wall_factor_.capacity() * sizeof(Vec2);
    for (const int axis : {0, 1})
    {
        const auto &field = fields_[axis];
        bytes +=
            fluxes_.links(axis).capacity() *
                sizeof(DualLink) +
            field.rows.capacity() * sizeof(Row) +
            field.link_data.capacity() * sizeof(LinkData) +
            (field.diagonal.capacity() +
             field.rhs.capacity()) *
                sizeof(double);
        for (const auto &row : field.rows)
            bytes += row.links.capacity() * sizeof(int);
    }
    return bytes;
}
} // namespace aviator
