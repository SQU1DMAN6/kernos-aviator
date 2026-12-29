#include "aviator/solver.hpp"
#include "aviator/wall.hpp"

#include <algorithm>
#include <chrono>
#include <limits>

namespace aviator
{
namespace
{
using Clock = std::chrono::steady_clock;

double elapsed (
    Clock::time_point start
)
{
    return std::chrono::duration<double, std::milli>(
               Clock::now() - start
    )
        .count();
}

Divergence divergence (
    const Grid &grid, const Velocity &velocity
)
{
    Divergence result;
    std::size_t fluid = 0;
    const auto &geometry = grid.geometry();
    const auto [nx, ny] = grid.layout().extent();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            if (!grid.fluid(i, j))
                continue;
            const double signed_value =
                grid.divergence(velocity, i, j);
            const double value = std::abs(signed_value);
            if (!std::isfinite(value))
            {
                result.mean_abs = result.maximum_abs =
                    value;
                return result;
            }
            result.mean_abs += value;
            result.integral_m2_s +=
                signed_value *
                geometry.volume()[grid.layout().cell(i, j)];
            result.maximum_abs =
                std::max(result.maximum_abs, value);
            ++fluid;
        }
    result.mean_abs /= fluid;
    return result;
}
} // namespace

PressureProjection::PressureProjection (
    const Grid &grid, Preconditioner kind
)
    : grid_(grid), stencils_(grid.layout().cells()),
      correction_(stencils_.size()), rhs_(stencils_.size()),
      residual_(stencils_.size()),
      direction_(stencils_.size()),
      product_(stencils_.size())
{
    const auto start = Clock::now();
    const auto &layout = grid.layout();
    const auto [nx, ny] = layout.extent();
    const auto [dx, dy] = layout.spacing();
    const auto &geometry = grid.geometry();
    cut_weights_.resize(stencils_.size());
    residual_scale_.resize(stencils_.size(), 1);
    constexpr std::array<int, 4> shift_x{-1, 1, 0, 0};
    constexpr std::array<int, 4> shift_y{0, 0, -1, 1};
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const int self = layout.cell(i, j);
            auto &stencil = stencils_[self];
            stencil.neighbour.fill(self);
            if (!grid.fluid(i, j))
                continue;
            residual_scale_[self] =
                dx * dy / geometry.volume()[self];
            double diagonal = 0;
            constexpr std::array<Component, 4> components{
                horizontal, horizontal, vertical, vertical};
            constexpr std::array<int, 4> face_x{0, 1, 0, 0};
            constexpr std::array<int, 4> face_y{0, 0, 0, 1};
            for (std::size_t edge = 0;
                 edge < shift_x.size();
                 ++edge)
            {
                const auto role =
                    grid.faces(components[edge])
                        .role(i + face_x[edge],
                              j + face_y[edge]);
                if (role == FaceRole::wall ||
                    role == FaceRole::inlet)
                    continue;
                const auto axis = components[edge];
                const auto f = grid.faces(axis).index(
                    i + face_x[edge], j + face_y[edge]
                );
                const double aperture =
                    geometry.faces(axis)[f].length;
                const double weight =
                    aperture * aperture /
                    (geometry.dual(axis).group_volume[f] *
                     dx * dy);
                cut_weights_[self][edge] = weight;
                if (role == FaceRole::interior ||
                    role == FaceRole::periodic)
                {
                    const auto [x, y] =
                        grid.cell_coordinates(
                            i + shift_x[edge],
                            j + shift_y[edge]
                        );
                    stencil.neighbour[edge] =
                        layout.cell(x, y);
                    diagonal += weight;
                }
                else if (role == FaceRole::outlet)
                {
                    // The reference pressure is half a cell
                    // from its centre.
                    stencil.anchor += weight;
                    diagonal += weight;
                }
            }
            if (!std::isfinite(diagonal))
                throw ConfigurationError(
                    "Pressure diagonal exceeds the finite "
                    "coefficient range"
                );
            stencil.inverse_diagonal =
                diagonal > 0 ? 1 / diagonal : 0;
        }

    std::vector<std::uint8_t> active(layout.cells()),
        fed(layout.cells());
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const auto cell = layout.cell(i, j);
            active[cell] = grid.fluid(i, j);
            fed[cell] = i == 0 &&
                        grid.faces(horizontal).role(0, j) ==
                            FaceRole::inlet;
        }
    regions_.emplace(stencils_, active, fed);
    preconditioned_.resize(stencils_.size());
    if (kind == Preconditioner::multigrid)
        multigrid_.emplace(layout.extent(),
                           stencils_,
                           cut_weights_);
    assembly_ms_ = elapsed(start);
}

double PressureProjection::apply_stencil (
    std::size_t index, const std::vector<double> &field
) const
{
    const auto &n = stencils_[index].neighbour;
    const double centre = field[index];
    const auto &weights = cut_weights_[index];
    return weights[0] * (centre - field[n[0]]) +
           weights[1] * (centre - field[n[1]]) +
           weights[2] * (centre - field[n[2]]) +
           weights[3] * (centre - field[n[3]]) +
           stencils_[index].anchor * centre;
}

double PressureProjection::precondition (
    bool initial, ProjectionReport &report
)
{
    const auto start = Clock::now();
    double weighted = 0;
    if (multigrid_)
    {
        multigrid_->apply(residual_, preconditioned_);
        for (std::size_t i = 0; i < residual_.size(); ++i)
            weighted += residual_[i] * preconditioned_[i];
    }
    else
        for (std::size_t i = 0; i < residual_.size(); ++i)
        {
            preconditioned_[i] =
                residual_[i] *
                stencils_[i].inverse_diagonal;
            weighted +=
                initial ? residual_[i] * preconditioned_[i]
                        : residual_[i] * residual_[i] *
                              stencils_[i].inverse_diagonal;
        }
    report.preconditioner_ms += elapsed(start);
    return weighted;
}

ProjectionReport PressureProjection::apply (
    Velocity &velocity,
    double dt_over_density,
    int limit,
    double *pressure_work
)
{
    ProjectionReport report;
    report.preconditioner = multigrid_
                                ? Preconditioner::multigrid
                                : Preconditioner::jacobi;
    report.assembly_ms = assembly_ms_;
    report.before = divergence(grid_, velocity);
    report.limit = limit;
    report.tolerance_per_s =
        std::max(1e-10, 1e-6 * report.before.maximum_abs);
    const auto [nx, ny] = grid_.layout().extent();

    report.tolerance_per_s =
        std::min(1e-7, report.tolerance_per_s);
    std::ranges::fill(correction_, 0.0);
    if (!std::isfinite(report.before.maximum_abs))
        return report;
    if (report.before.maximum_abs <= report.tolerance_per_s)
    {
        report.after = report.before;
        report.initial_residual_pa_m2 =
            report.final_residual_pa_m2 =
                report.residual_pa_m2 =
                    report.before.maximum_abs /
                    dt_over_density;
        report.converged =
            std::isfinite(report.residual_pa_m2);
        return report;
    }

    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const auto cell = grid_.layout().cell(i, j);
            rhs_[cell] =
                !regions_->active(cell)
                    ? 0
                    : -grid_.divergence(velocity, i, j) /
                          dt_over_density;
            rhs_[cell] /= residual_scale_[cell];
        }
    regions_->remove_component_means(rhs_);
    std::ranges::copy(rhs_, residual_.begin());
    const auto maximum_abs = [] (double a, double b)
    { return std::abs(a) < std::abs(b); };
    report.initial_residual_pa_m2 =
        std::abs(*std::ranges::max_element(rhs_,
                                           maximum_abs));
    report.initial_residual_pa_m2 =
        report.before.maximum_abs / dt_over_density;
    report.final_residual_pa_m2 = report.residual_pa_m2 =
        report.initial_residual_pa_m2;
    double weighted = precondition(true, report);
    std::ranges::copy(preconditioned_, direction_.begin());

    const double target = 0.98 * report.tolerance_per_s;
    for (int iteration = 0; iteration < limit; ++iteration)
    {
        const auto operator_start = Clock::now();
        for (std::size_t i = 0; i < direction_.size(); ++i)
            product_[i] = apply_stencil(i, direction_);
        report.operator_ms += elapsed(operator_start);

        const auto vector_start = Clock::now();
        double norm = 0;
        for (std::size_t i = 0; i < direction_.size(); ++i)
            norm += direction_[i] * product_[i];
        if (!std::isfinite(norm) ||
            !std::isfinite(weighted) || norm <= 0 ||
            weighted <= 0)
            return report;

        const double alpha = weighted / norm;
        double maximum_residual = 0;
        for (std::size_t i = 0; i < residual_.size(); ++i)
        {
            correction_[i] += alpha * direction_[i];
            residual_[i] -= alpha * product_[i];
            if (!std::isfinite(residual_[i]))
            {
                report.final_residual_pa_m2 =
                    report.residual_pa_m2 =
                        std::numeric_limits<
                            double>::infinity();
                return report;
            }
            maximum_residual =
                std::max(maximum_residual,
                         std::abs(residual_[i]) *
                             residual_scale_[i]);
        }
        report.vector_ms += elapsed(vector_start);
        ++report.iterations;
        report.final_residual_pa_m2 =
            report.residual_pa_m2 = maximum_residual;
        if (maximum_residual * dt_over_density <= target)
        {
            regions_->remove_component_means(correction_);
            report.final_residual_pa_m2 = 0;
            for (std::size_t i = 0; i < residual_.size();
                 ++i)
                report.final_residual_pa_m2 = std::max(
                    report.final_residual_pa_m2,
                    std::abs(
                        rhs_[i] -
                        apply_stencil(i, correction_)
                    ) * residual_scale_[i]
                );
            subtract_gradient(velocity,
                              correction_,
                              dt_over_density,
                              pressure_work);
            report.after = divergence(grid_, velocity);
            report.residual_pa_m2 =
                report.after.maximum_abs / dt_over_density;
            report.converged =
                std::isfinite(report.residual_pa_m2) &&
                report.final_residual_pa_m2 *
                        dt_over_density <=
                    report.tolerance_per_s &&
                report.after.maximum_abs <=
                    report.tolerance_per_s;
            return report;
        }

        const double next_weighted =
            precondition(false, report);
        const auto direction_start = Clock::now();
        const double beta = next_weighted / weighted;
        for (std::size_t i = 0; i < direction_.size(); ++i)
            direction_[i] =
                preconditioned_[i] + beta * direction_[i];
        report.vector_ms += elapsed(direction_start);
        weighted = next_weighted;
    }
    return report;
}

void PressureProjection::add_correction (
    std::vector<double> &pressure
)
{
    for (std::size_t i = 0; i < pressure.size(); ++i)
        pressure[i] += correction_[i];
    regions_->remove_component_means(pressure);
}

void PressureProjection::subtract_gradient (
    Velocity &velocity,
    const std::vector<double> &pressure,
    double dt_over_density,
    double *pressure_work
) const
{
    const auto &geometry = grid_.geometry();
    for (const auto axis : {horizontal, vertical})
    {
        const auto &face = grid_.faces(axis);
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto f = face.index(i, j);
                const auto role = face.roles[f];
                if (role == FaceRole::wall ||
                    role == FaceRole::inlet)
                    continue;
                const auto [x, y] = grid_.cell_coordinates(
                    i - (axis == horizontal),
                    j - (axis == vertical)
                );
                const double left =
                    pressure[grid_.layout().cell(x, y)];
                const double right =
                    role == FaceRole::outlet
                        ? 0
                        : pressure[grid_.layout().cell(i,
                                                       j)];
                const double jump = right - left;
                const double aperture =
                    geometry.faces(axis)[f].length;
                const double before = velocity[axis][f];
                velocity[axis][f] -=
                    (dt_over_density * aperture /
                     geometry.dual(axis).group_volume[f]) *
                    jump;
                if (pressure_work)
                    *pressure_work -=
                        .5 * (before + velocity[axis][f]) *
                        aperture * jump;
            }
    }
}

std::size_t PressureProjection::memory_bytes () const
{
    return stencils_.capacity() * sizeof(PressureRow) +
           cut_weights_.capacity() *
               sizeof(std::array<double, 4>) +
           residual_scale_.capacity() * sizeof(double) +
           regions_->memory_bytes() +
           (correction_.capacity() + rhs_.capacity() +
            residual_.capacity() + direction_.capacity() +
            product_.capacity() +
            preconditioned_.capacity()) *
               sizeof(double) +
           (multigrid_ ? multigrid_->memory_bytes() : 0);
}

Solver::Solver (
    const Configuration &config
)
    : grid_(GridLayout(config.grid, config.domain),
            config.boundary,
            config.cylinder
                ? std::make_optional<Circle>(config.centre,
                                             config.radius)
                : std::nullopt),
      cut_momentum_(grid_.geometry()),
      density_(config.density),
      viscosity_(config.viscosity),
      body_force_(config.body_force), dt_(config.dt),
      maximum_dt_(config.dt),
      minimum_dt_(config.minimum_dt > 0
                      ? config.minimum_dt
                      : std::min(config.dt, 1e-6)),
      adaptive_cfl_(config.adaptive_cfl),
      adaptive_(config.adaptive),
      limit_(
          config.pressure_iterations != 0
              ? config.pressure_iterations
              : 8 * std::max(grid_.layout().extent().width,
                             grid_.layout().extent().height)
      ),
      velocity_(grid_.make_velocity()),
      candidate_(grid_.make_velocity()),
      pressure_(grid_.layout().cells()),
      candidate_pressure_(pressure_.size()),
      projection_(grid_, config.preconditioner)
{
    validate(config);
    measure_work_ = config.snapshot_diagnostics ||
                    !config.energy_history.empty();
    geometry_bytes_ =
        grid_.geometry().memory_bytes() +
        (grid_.wall() ? grid_.wall()->memory_bytes() : 0);
    cut_storage_bytes_ =
        geometry_bytes_ + cut_momentum_.memory_bytes();
}

void Solver::check_velocity (
    const Velocity &velocity
)
{
    const auto [dx, dy] = grid_.layout().spacing();
    std::array<double, 2> maximum{};
    for (const auto component : {horizontal, vertical})
        for (const double value : velocity[component])
        {
            if (!std::isfinite(value))
                throw NumericalError("Non-finite velocity");
            maximum[component] =
                std::max(maximum[component],
                         std::abs(value));
        }
    report_.maximum_speed =
        std::hypot(maximum[horizontal], maximum[vertical]);
    report_.local_advective_rate = 0;
    const auto [nx, ny] = grid_.layout().extent();
    const auto &u = grid_.faces(horizontal);
    const auto &v = grid_.faces(vertical);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (grid_.fluid(i, j))
            {
                const double x = std::max(
                    std::abs(
                        velocity[horizontal][u.index(i, j)]
                    ),
                    std::abs(velocity[horizontal]
                                     [u.index(i + 1, j)])
                );
                const double y = std::max(
                    std::abs(
                        velocity[vertical][v.index(i, j)]
                    ),
                    std::abs(velocity[vertical]
                                     [v.index(i, j + 1)])
                );
                report_.local_advective_rate =
                    std::max(report_.local_advective_rate,
                             x / dx + y / dy);
            }
    report_.courant = dt_ * report_.local_advective_rate;
    if (!std::isfinite(report_.courant) ||
        report_.courant > 1 ||
        !std::isfinite(report_.maximum_speed))
        throw NumericalError(
            "Excessive velocity or advective timestep "
            "limit exceeded"
        );
}

void Solver::project ()
{
    const auto start = Clock::now();
    report_.projection = projection_.apply(
        candidate_,
        dt_ / density_,
        limit_,
        report_.operator_work
            ? &report_.operator_work->pressure
            : nullptr
    );
    report_.pressure_ms = elapsed(start);
    if (!report_.projection.converged)
        throw NumericalError(
            "Pressure projection failed to converge"
        );
    check_velocity(candidate_);
}

void Solver::measure_channel (
    const std::vector<double> &pressure, bool initial
)
{
    if (!grid_.boundary().channel)
        return;

    const auto [nx, ny] = grid_.layout().extent();
    const double dy = grid_.layout().spacing().y;
    const auto &u = grid_.faces(horizontal);
    auto &flow = report_.channel.emplace();
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    int count = 0;
    if (!initial)
        flow.outlet_pressure_change = 0;
    for (int j = 0; j < ny; ++j)
    {
        if (u.role(0, j) == FaceRole::inlet)
            flow.inlet_flux +=
                dy * candidate_[horizontal][u.index(0, j)];
        if (u.role(nx, j) == FaceRole::outlet)
        {
            const double speed =
                candidate_[horizontal][u.index(nx, j)];
            flow.outlet_flux += dy * speed;
            if (speed < 0)
            {
                const auto &v = grid_.faces(vertical);
                const double tangent =
                    .5 *
                    (candidate_[vertical]
                               [v.index(nx - 1, j)] +
                     candidate_[vertical]
                               [v.index(nx - 1, j + 1)]);
                const double incoming = -dy * speed;
                flow.backflow += incoming;
                flow.backflow_height += dy;
                flow.backflow_interior_momentum.x +=
                    density_ * incoming * speed;
                flow.backflow_interior_momentum.y +=
                    density_ * incoming * tangent;
                flow.backflow_interior_power +=
                    .5 * density_ * incoming *
                    (speed * speed + tangent * tangent);
            }
            const auto cell =
                grid_.layout().cell(nx - 1, j);
            const double value = pressure[cell];
            if (!initial)
                flow.outlet_pressure_change = std::max(
                    flow.outlet_pressure_change,
                    std::abs(value - pressure_[cell])
                );
            low = std::min(low, value);
            high = std::max(high, value);
            flow.outlet_adjacent_pressure += value;
            ++count;
        }
    }
    {
        const auto &d = report_.projection.after;
        const auto domain = grid_.layout().domain();
        const double area = domain.x * domain.y;
        const double flux_scale =
            area * report_.maximum_speed /
            std::min(grid_.layout().spacing().x, dy);
        const double roundoff =
            128 * std::numeric_limits<double>::epsilon() *
            flux_scale;
        const double boundary_balance =
            flow.outlet_flux - flow.inlet_flux;
        flow.mass_closure_defect =
            d.integral_m2_s - boundary_balance;
        flow.mass_closure_bound = roundoff;
        if (!std::isfinite(boundary_balance) ||
            std::abs(*flow.mass_closure_defect) >
                roundoff ||
            std::abs(boundary_balance) >
                area * report_.projection.tolerance_per_s +
                    roundoff)
            throw NumericalError(
                "Cut-cell global volume flux did not close"
            );
    }
    flow.outlet_adjacent_pressure /= count;
    flow.outlet_pressure_range = high - low;
    const double significant =
        1e-9 * std::max(flow.inlet_flux,
                        std::abs(flow.outlet_flux));
    backflow_steps_ =
        flow.backflow > significant
            ? (initial ? 1 : backflow_steps_ + 1)
            : 0;
    flow.backflow_steps = backflow_steps_;
    flow.outlet_qualified = flow.backflow <= significant;
    backflow_observed_ |= !flow.outlet_qualified;
}

void Solver::audit_momentum ()
{
    auto &balance = *report_.momentum;
    const auto &layout = grid_.layout();
    const auto [nx, ny] = layout.extent();
    const auto [dx, dy] = layout.spacing();
    Vec2 force{}, absolute_force{};
    const auto add = [&] (Vec2 traction)
    {
        force.x += traction.x;
        force.y += traction.y;
        absolute_force.x += std::abs(traction.x);
        absolute_force.y += std::abs(traction.y);
    };
    for (const auto &arc : grid_.geometry().surface())
    {
        const double p = candidate_pressure_[arc.cell];
        add({p * arc.normal_integral.x,
             p * arc.normal_integral.y});
    }
    balance.obstacle_pressure = {dt_ * force.x,
                                 dt_ * force.y};
    force = {};
    // Pressures are stored relative to the prescribed
    // outlet.
    if (!grid_.boundary().periodic_x)
        for (int j = 0; j < ny; ++j)
        {
            add({dy *
                     candidate_pressure_[layout.cell(0, j)],
                 0});
            if (!grid_.boundary().channel)
                add({-dy * candidate_pressure_
                               [layout.cell(nx - 1, j)],
                     0});
        }
    if (!grid_.boundary().periodic_y)
        for (int i = 0; i < nx; ++i)
        {
            add(
                {0,
                 dx *
                     candidate_pressure_[layout.cell(i, 0)]}
            );
            add({0,
                 -dx * candidate_pressure_
                           [layout.cell(i, ny - 1)]});
        }

    balance.outer_pressure = {dt_ * force.x, dt_ * force.y};
    balance.pressure = {balance.obstacle_pressure.x +
                            balance.outer_pressure.x,
                        balance.obstacle_pressure.y +
                            balance.outer_pressure.y};
    balance.change = cut_momentum_.change(velocity_,
                                          candidate_,
                                          density_);
    const double epsilon =
        std::numeric_limits<double>::epsilon();
    for (const auto axis : {horizontal, vertical})
    {
        const auto value = [axis] (const Vec2 &v)
        { return axis == horizontal ? v.x : v.y; };
        double state_scale = 0;
        const auto &volume =
            grid_.geometry().dual(axis).group_volume;
        for (std::size_t i = 0; i < volume.size(); ++i)
            state_scale += density_ * volume[i] *
                           (std::abs(candidate_[axis][i]) +
                            std::abs(velocity_[axis][i]));
        double &bound = axis == horizontal
                            ? balance.residual_bound.x
                            : balance.residual_bound.y;
        bound +=
            256 * epsilon *
            (state_scale + dt_ * value(absolute_force));
        double &defect = axis == horizontal
                             ? balance.defect.x
                             : balance.defect.y;
        defect =
            value(balance.change) -
            (value(balance.advective) +
             value(balance.outer_viscous) +
             value(balance.obstacle_viscous) +
             value(balance.constraint) +
             value(balance.body) + value(balance.pressure));
        if (!std::isfinite(defect) ||
            std::abs(defect) > bound)
            throw NumericalError(
                "Cut-cell coupled momentum impulse did not "
                "close"
            );
    }
}

void Solver::choose_next ()
{
    next_dt_ = maximum_dt_;
    next_limit_ = "configured-maximum";
    next_reconstruction_rate_ =
        cut_momentum_.reconstruction_rate(velocity_);
    if (!adaptive_)
        return;
    const auto cap =
        [&] (double rate, std::string_view condition)
    {
        if (rate > 0 && adaptive_cfl_ / rate < next_dt_)
        {
            next_dt_ = adaptive_cfl_ / rate;
            next_limit_ = condition;
        }
    };
    cap(report_.local_advective_rate, "local-advection");
    cap(next_reconstruction_rate_,
        "reconstructed-dual-flux");
}

void Solver::initialise (
    Vec2 scale
)
{
    const auto start = Clock::now();
    report_ = {};
    dt_ = adaptive_ ? minimum_dt_ : maximum_dt_;
    backflow_observed_ = false;
    candidate_ = grid_.initial_velocity(scale);
    check_velocity(candidate_);
    project();
    std::ranges::fill(candidate_pressure_, 0.0);
    measure_channel(candidate_pressure_, true);
    velocity_.swap(candidate_);
    pressure_.swap(candidate_pressure_);
    wall_force_.clear();
    initialised_ = true;
    steps_ = 0;
    time_ = 0;
    last_dt_ = 0;
    rejected_steps_ = 0;
    report_.minimum_dt = minimum_dt_;
    choose_next();
    report_.accepted = true;
    report_.solver_ms = elapsed(start);
}

void Solver::advance ()
{
    const auto start = Clock::now();
    dt_ = next_dt_;
    auto condition = next_limit_;
    std::string attempted_reason;
    for (;;)
    {
        report_ = {};
        report_.attempted_dt = dt_;
        report_.minimum_dt = minimum_dt_;
        report_.limiting_condition = condition;
        report_.reconstruction_rate =
            next_reconstruction_rate_;
        try
        {
            if (steps_ == std::numeric_limits<
                              std::size_t>::max() ||
                !std::isfinite(time() + dt_))
                throw NumericalError(
                    "Simulation time is outside the "
                    "supported range"
                );
            if (dt_ < minimum_dt_)
                throw NumericalError(
                    "Stable timestep is below the "
                    "permitted minimum"
                );
            if (dt_ * next_reconstruction_rate_ > 1)
                throw NumericalError(
                    "Reconstructed dual-flux timestep "
                    "limit exceeded"
                );
            attempt_step();
            report_.accepted = true;
            report_.accepted_dt = dt_;
            report_.rejected_steps = rejected_steps_;
            report_.rejection_reason =
                std::move(attempted_reason);
            last_dt_ = dt_;
            if (adaptive_)
                time_ += dt_;
            ++steps_;
            choose_next();
            report_.solver_ms = elapsed(start);
            return;
        }
        catch (const NumericalError &error)
        {
            report_.rejected_steps = ++rejected_steps_;
            report_.rejection_reason = error.what();
            if (!adaptive_ || dt_ * .5 < minimum_dt_)
                throw;
            attempted_reason = error.what();
            dt_ *= .5;
            condition = "rejected-step-retry";
        }
    }
}

void Solver::attempt_step ()
{
    if (measure_work_)
        report_.operator_work.emplace();
    const auto momentum_start = Clock::now();
    report_.momentum =
        cut_momentum_.predict(velocity_,
                              density_,
                              viscosity_,
                              dt_,
                              candidate_,
                              candidate_wall_force_,
                              report_.operator_work
                                  ? &*report_.operator_work
                                  : nullptr,
                              body_force_);
    report_.momentum_ms = elapsed(momentum_start);
    projection_.subtract_gradient(
        candidate_,
        pressure_,
        dt_ / density_,
        report_.operator_work
            ? &report_.operator_work->pressure
            : nullptr
    );
    project();
    std::ranges::copy(pressure_,
                      candidate_pressure_.begin());
    projection_.add_correction(candidate_pressure_);
    if (!std::ranges::all_of(candidate_pressure_,
                             [] (double p)
                             { return std::isfinite(p); }))
        throw NumericalError("Non-finite pressure");
    audit_momentum();
    measure_channel(candidate_pressure_, false);
    wall_force_.swap(candidate_wall_force_);
    velocity_.swap(candidate_);
    pressure_.swap(candidate_pressure_);
}

std::size_t Solver::memory_bytes () const
{
    std::size_t bytes = cut_storage_bytes_ +
                        (wall_force_.capacity() +
                         candidate_wall_force_.capacity()) *
                            sizeof(Vec2) +
                        projection_.memory_bytes() +
                        (pressure_.capacity() +
                         candidate_pressure_.capacity()) *
                            sizeof(double);
    for (const auto component : {horizontal, vertical})
        bytes += grid_.faces(component).roles.capacity() +
                 (velocity_[component].capacity() +
                  candidate_[component].capacity()) *
                     sizeof(double);
    return bytes;
}
} // namespace aviator
