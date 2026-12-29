#include "aviator/cut_momentum.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace aviator
{
namespace
{
double limited_slope (
    double upstream, double downstream
)
{
    if ((upstream > 0 && downstream > 0) ||
        (upstream < 0 && downstream < 0))
        return std::copysign(
            std::min({2 * std::abs(upstream),
                      2 * std::abs(downstream),
                      .5 *
                          std::abs(upstream + downstream)}),
            upstream
        );
    return 0;
}
} // namespace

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
        field.reconstruction_flux.resize(
            dual.volume.size()
        );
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
                        ? !geometry.boundary().periodic_x &&
                              (i == 0 ||
                               (!geometry.boundary()
                                     .channel &&
                                i == dual.extent.width - 1))
                        : !geometry.boundary().periodic_y &&
                              (j == 0 ||
                               j == dual.extent.height - 1);

        // Only rectangular, unaggregated stencils support
        // the Cartesian slope. A cut or prescribed row
        // still transports through its actual shared flux.
        const auto h = geometry.layout().spacing();
        const double full = h.x * h.y;
        const auto regular = [&] (int f)
        {
            return f >= 0 && !field.rows[f].fixed &&
                   dual.group_volume[f] == dual.volume[f] &&
                   std::abs(dual.volume[f] - full) <
                       1e-11 * full;
        };
        field.upstream.resize(links.size(), {-1, -1});
        for (std::size_t e = 0; e < links.size(); ++e)
        {
            const auto &link = links[e];
            if (!regular(link.minus) || !regular(link.plus))
                continue;
            const auto neighbour = [&] (int f, int sign)
            {
                const int i =
                    f % dual.extent.width +
                    sign * (link.normal_axis == 0);
                const int j =
                    f / dual.extent.width +
                    sign * (link.normal_axis == 1);
                if ((!dual.periodic_x &&
                     (i < 0 || i >= dual.extent.width)) ||
                    (!dual.periodic_y &&
                     (j < 0 || j >= dual.extent.height)))
                    return -1;
                const int n =
                    static_cast<int>(dual.index(i, j));
                return regular(n) ? n : -1;
            };
            if (neighbour(link.minus, 1) == link.plus)
                field.upstream[e] = {
                    neighbour(link.minus, -1),
                    neighbour(link.plus, 1)};
        }
        if (!geometry.cylinder())
            continue;
        const auto [dx, dy] = geometry.layout().spacing();
        const auto [cx, cy] = geometry.cylinder()->centre();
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
                             geometry.cylinder()->radius());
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
    OperatorWork *work,
    Vec2 body_force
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
        const double acceleration =
            axis == 0 ? body_force.x : body_force.y;
        double body_rate = 0;
        for (std::size_t e = 0; e < links.size(); ++e)
        {
            const auto &link = links[e];
            const double q = density * link.flux(old);
            const bool inlet =
                link.boundary == CutBoundary::inlet;
            const bool moving_wall =
                link.boundary == CutBoundary::wall &&
                axis == 0 && link.normal_axis == 1 &&
                link.plus < 0;
            const double diffusion =
                link.boundary == CutBoundary::outlet ||
                        (inlet && axis == 0)
                    ? 0
                    : viscosity * link.length /
                          link.distance;
            const double external =
                inlet && axis == 0 ? old[axis][link.plus]
                : moving_wall
                    ? geometry_.boundary().top_wall_speed
                    : 0;
            double correction = 0;
            const int upstream =
                field.upstream[e][q >= 0 ? 0 : 1];
            if (upstream >= 0 && q != 0)
            {
                const int donor =
                    q >= 0 ? link.minus : link.plus;
                const int receiver =
                    q >= 0 ? link.plus : link.minus;
                correction =
                    .5 * q *
                    limited_slope(
                        state[donor] - state[upstream],
                        state[receiver] - state[donor]
                    );
                ++report.reconstructed_links;
            }
            field.link_data[e] = {
                std::max(0., q) + diffusion,
                std::max(0., -q) + diffusion,
                external,
                correction,
                q,
                diffusion};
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
            const double source = density *
                                  dual.group_volume[i] *
                                  acceleration;
            body_rate += source;
            double rhs = storage * old[axis][i] + source;
            for (const int e : field.rows[i].links)
            {
                const auto &link = links[e];
                const auto &data = field.link_data[e];
                const bool on_minus =
                    link.minus == static_cast<int>(i);
                diagonal += on_minus ? data.positive
                                     : data.negative;
                rhs += on_minus ? -data.correction
                                : data.correction;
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
                    work->body +=
                        midpoint(static_cast<int>(i)) *
                        density * dual.group_volume[i] *
                        acceleration;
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

        double advective = 0, outer_viscous = 0;
        for (std::size_t e = 0; e < links.size(); ++e)
        {
            const auto &link = links[e];
            if (!work &&
                link.boundary == CutBoundary::interior)
                continue;
            const auto &data = field.link_data[e];
            const double left = link.minus < 0
                                    ? data.outside_velocity
                                    : state[link.minus];
            const double right = link.plus < 0
                                     ? data.outside_velocity
                                     : state[link.plus];
            const double q = data.mass_flux;
            const double advective_flux =
                q * (q >= 0 ? left : right) +
                data.correction;
            const double diffusive_flux =
                data.diffusion * (left - right);
            if (work)
            {
                const double dual_test =
                    midpoint(link.plus) -
                    midpoint(link.minus);
                work->advection +=
                    dual_test * advective_flux;
                work->viscosity +=
                    dual_test * diffusive_flux;
            }
            if (link.boundary != CutBoundary::interior)
            {
                const double sign = link.minus < 0 ? 1 : -1;
                advective += sign * advective_flux;
                outer_viscous += sign * diffusive_flux;
            }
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
        (axis == 0 ? report.body.x : report.body.y) =
            body_rate * dt;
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
             report.constraint.x + report.body.x),
        report.change.y -
            (report.advective.y + report.outer_viscous.y +
             report.obstacle_viscous.y +
             report.constraint.y + report.body.y)};
    if (std::abs(report.defect.x) >
            report.residual_bound.x ||
        std::abs(report.defect.y) > report.residual_bound.y)
        throw NumericalError("Cut-cell momentum predictor "
                             "impulse did not close");
    return report;
}
double CutMomentum::reconstruction_rate (
    const Velocity &velocity
)
{
    double rate = 0;
    for (int axis : {0, 1})
    {
        auto &field = fields_[axis];
        const auto &links = fluxes_.links(axis);
        const auto &volume =
            geometry_.dual(axis).group_volume;
        std::ranges::fill(field.reconstruction_flux,
                          Vec2{});
        for (std::size_t e = 0; e < links.size(); ++e)
        {
            const auto &link = links[e];
            if (field.upstream[e][0] < 0 &&
                field.upstream[e][1] < 0)
                continue;
            const double q = link.flux(velocity);
            if (field.upstream[e][q >= 0 ? 0 : 1] < 0)
                continue;
            if (q >= 0)
            {
                field.reconstruction_flux[link.minus].x +=
                    q;
                field.reconstruction_flux[link.plus].y += q;
            }
            else
            {
                field.reconstruction_flux[link.plus].x -= q;
                field.reconstruction_flux[link.minus].y -=
                    q;
            }
        }
        for (std::size_t i = 0; i < volume.size(); ++i)
            if (volume[i] > 0)
            {
                const auto q = field.reconstruction_flux[i];
                rate = std::max(
                    rate, std::max(q.x, q.y) / volume[i]
                );
            }
    }
    return rate;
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
            field.upstream.capacity() *
                sizeof(std::array<int, 2>) +
            (field.diagonal.capacity() +
             field.rhs.capacity()) *
                sizeof(double);
        for (const auto &row : field.rows)
            bytes += row.links.capacity() * sizeof(int);
    }
    return bytes;
}
} // namespace aviator
