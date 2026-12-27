#include "aviator/solver.hpp"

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
    const auto [nx, ny] = grid.layout().extent();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            if (!grid.occupancy().fluid(i, j))
                continue;
            const double value =
                std::abs(grid.divergence(velocity, i, j));
            if (!std::isfinite(value))
            {
                result.mean_abs = result.maximum_abs =
                    value;
                return result;
            }
            result.mean_abs += value;
            result.maximum_abs =
                std::max(result.maximum_abs, value);
            ++fluid;
        }
    result.mean_abs /= fluid;
    return result;
}
} // namespace

namespace numerical
{
void advect (
    const Grid &grid,
    const Velocity &input,
    double dt,
    Velocity &output
)
{
    const auto [dx, dy] = grid.layout().spacing();
    for (const auto component : {horizontal, vertical})
    {
        const auto &face = grid.faces(component);
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto index = face.index(i, j);
                if (!face.open[index])
                {
                    output[component][index] = 0;
                    continue;
                }
                const Vec2 point{(i + face.offset.x) * dx,
                                 (j + face.offset.y) * dy};
                // The component at its own face is already
                // a sample.
                const Vec2 velocity{
                    component == horizontal
                        ? input[component][index]
                        : grid.sample_component(input,
                                                horizontal,
                                                point),
                    component == vertical
                        ? input[component][index]
                        : grid.sample_component(input,
                                                vertical,
                                                point)};
                const auto trace = trace_segment(
                    grid.occupancy(),
                    point,
                    departure(point, velocity, dt)
                );
                double sample = 0;
                if (trace.end == TraceEnd::complete)
                    sample = grid.sample_component(
                        input, component, trace.point
                    );
                else if (trace.end == TraceEnd::invalid)
                    sample = std::numeric_limits<
                        double>::quiet_NaN();
                output[component][index] = sample;
            }
    }
}

void diffuse (
    const Grid &grid,
    const Velocity &input,
    double viscosity_dt,
    Velocity &output
)
{
    const auto [dx, dy] = grid.layout().spacing();
    const double rx = viscosity_dt / (dx * dx);
    const double ry = viscosity_dt / (dy * dy);
    for (const auto component : {horizontal, vertical})
    {
        const auto &face = grid.faces(component);
        const auto &field = input[component];
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto index = face.index(i, j);
                if (!face.open[index])
                {
                    output[component][index] = 0;
                    continue;
                }
                const double value = field[index];
                const auto neighbour =
                    [&] (int x, int y, bool tangential)
                {
                    if (face.active(x, y))
                        return field[face.index(x, y)];
                    return tangential ? -value : 0.0;
                };
                output[component][index] =
                    value +
                    rx * (neighbour(i - 1,
                                    j,
                                    component == vertical) -
                          value +
                          neighbour(i + 1,
                                    j,
                                    component == vertical) -
                          value) +
                    ry * (neighbour(i,
                                    j - 1,
                                    component ==
                                        horizontal) -
                          value +
                          neighbour(i,
                                    j + 1,
                                    component ==
                                        horizontal) -
                          value);
            }
    }
}
} // namespace numerical

PressureProjection::PressureProjection (
    const Grid &grid
)
    : grid_(grid), stencils_(grid.layout().cells()),
      component_(stencils_.size(), -1),
      correction_(stencils_.size()), rhs_(stencils_.size()),
      residual_(stencils_.size()),
      direction_(stencils_.size()),
      product_(stencils_.size())
{
    const auto &layout = grid.layout();
    const auto [nx, ny] = layout.extent();
    const auto [dx, dy] = layout.spacing();
    wx_ = 1 / (dx * dx);
    wy_ = 1 / (dy * dy);
    if (!std::isfinite(2 * (wx_ + wy_)) || wx_ <= 0 ||
        wy_ <= 0)
        throw ConfigurationError(
            "Pressure stencil coefficients are outside the "
            "supported range"
        );

    constexpr std::array<int, 4> shift_x{-1, 1, 0, 0};
    constexpr std::array<int, 4> shift_y{0, 0, -1, 1};
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const int self = layout.cell(i, j);
            auto &stencil = stencils_[self];
            stencil.neighbour.fill(self);
            if (!grid.occupancy().fluid(i, j))
                continue;
            double diagonal = 0;
            for (std::size_t edge = 0;
                 edge < shift_x.size();
                 ++edge)
            {
                const int x = i + shift_x[edge];
                const int y = j + shift_y[edge];
                if (grid.occupancy().fluid(x, y))
                {
                    stencil.neighbour[edge] =
                        layout.cell(x, y);
                    diagonal += edge < 2 ? wx_ : wy_;
                }
            }
            stencil.inverse_diagonal =
                diagonal > 0 ? 1 / diagonal : 0;
        }

    std::vector<int> pending;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const int cell = layout.cell(i, j);
            if (component_[cell] >= 0 ||
                !grid.occupancy().fluid(i, j))
                continue;
            const int component =
                static_cast<int>(component_sizes_.size());
            component_[cell] = component;
            pending.push_back(cell);
            for (std::size_t next = 0;
                 next < pending.size();
                 ++next)
                for (const int neighbour :
                     stencils_[pending[next]].neighbour)
                    if (component_[neighbour] < 0)
                    {
                        component_[neighbour] = component;
                        pending.push_back(neighbour);
                    }

            component_sizes_.push_back(
                static_cast<int>(pending.size())
            );
            pending.clear();
        }
    component_sum_.resize(component_sizes_.size());
}

void PressureProjection::zero_mean (
    std::vector<double> &field
)
{
    std::ranges::fill(component_sum_, 0.0);
    for (std::size_t i = 0; i < field.size(); ++i)
        if (component_[i] >= 0)
            component_sum_[component_[i]] += field[i];
    for (std::size_t i = 0; i < component_sum_.size(); ++i)
        component_sum_[i] /= component_sizes_[i];
    for (std::size_t i = 0; i < field.size(); ++i)
        if (component_[i] >= 0)
            field[i] -= component_sum_[component_[i]];
}

double PressureProjection::apply_stencil (
    std::size_t index, const std::vector<double> &field
) const
{
    const auto &n = stencils_[index].neighbour;
    const double centre = field[index];
    return wx_ * ((centre - field[n[0]]) +
                  (centre - field[n[1]])) +
           wy_ * ((centre - field[n[2]]) +
                  (centre - field[n[3]]));
}

ProjectionReport PressureProjection::apply (
    Velocity &velocity, double dt_over_density, int limit
)
{
    ProjectionReport report;
    report.before = divergence(grid_, velocity);
    report.limit = limit;
    report.tolerance_per_s =
        std::max(1e-10, 1e-6 * report.before.maximum_abs);
    const auto [nx, ny] = grid_.layout().extent();

    std::ranges::fill(correction_, 0.0);
    if (!std::isfinite(report.before.maximum_abs))
        return report;
    if (report.before.maximum_abs <= report.tolerance_per_s)
    {
        report.after = report.before;
        report.residual_pa_m2 =
            report.before.maximum_abs / dt_over_density;
        report.converged =
            std::isfinite(report.residual_pa_m2);
        return report;
    }

    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const auto cell = grid_.layout().cell(i, j);
            rhs_[cell] =
                component_[cell] < 0
                    ? 0
                    : -grid_.divergence(velocity, i, j) /
                          dt_over_density;
        }
    zero_mean(rhs_);

    double weighted = 0;
    for (std::size_t i = 0; i < residual_.size(); ++i)
    {
        residual_[i] = rhs_[i];
        direction_[i] =
            rhs_[i] * stencils_[i].inverse_diagonal;
        weighted += rhs_[i] * direction_[i];
    }

    report.residual_pa_m2 =
        report.before.maximum_abs / dt_over_density;
    const double target = 0.98 * report.tolerance_per_s;
    for (int iteration = 0; iteration < limit; ++iteration)
    {
        double norm = 0;
        for (std::size_t i = 0; i < direction_.size(); ++i)
        {
            product_[i] = apply_stencil(i, direction_);
            norm += direction_[i] * product_[i];
        }
        if (!std::isfinite(norm) ||
            !std::isfinite(weighted) || norm <= 0 ||
            weighted <= 0)
            return report;

        const double alpha = weighted / norm;
        double next_weighted = 0;
        double maximum_residual = 0;
        for (std::size_t i = 0; i < residual_.size(); ++i)
        {
            correction_[i] += alpha * direction_[i];
            residual_[i] -= alpha * product_[i];
            if (!std::isfinite(residual_[i]))
            {
                report.residual_pa_m2 =
                    std::numeric_limits<double>::infinity();
                return report;
            }
            maximum_residual =
                std::max(maximum_residual,
                         std::abs(residual_[i]));
            next_weighted += residual_[i] * residual_[i] *
                             stencils_[i].inverse_diagonal;
        }
        ++report.iterations;
        report.residual_pa_m2 = maximum_residual;
        if (maximum_residual * dt_over_density <= target)
        {
            zero_mean(correction_);
            subtract_gradient(velocity,
                              correction_,
                              dt_over_density);
            report.after = divergence(grid_, velocity);
            report.residual_pa_m2 =
                report.after.maximum_abs / dt_over_density;
            report.converged =
                std::isfinite(report.residual_pa_m2) &&
                report.after.maximum_abs <=
                    report.tolerance_per_s;
            return report;
        }

        const double beta = next_weighted / weighted;
        for (std::size_t i = 0; i < direction_.size(); ++i)
            direction_[i] =
                residual_[i] *
                    stencils_[i].inverse_diagonal +
                beta * direction_[i];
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
    zero_mean(pressure);
}

void PressureProjection::subtract_gradient (
    Velocity &velocity,
    const std::vector<double> &pressure,
    double dt_over_density
) const
{
    const auto [dx, dy] = grid_.layout().spacing();
    for (const auto component : {horizontal, vertical})
    {
        const auto &face = grid_.faces(component);
        const int offset_x = component == horizontal;
        const int offset_y = component == vertical;
        const double scale =
            dt_over_density / (offset_x ? dx : dy);
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto index = face.index(i, j);
                if (face.open[index])
                    velocity[component][index] -=
                        scale *
                        (pressure[grid_.layout().cell(i,
                                                      j)] -
                         pressure[grid_.layout().cell(
                             i - offset_x, j - offset_y
                         )]);
            }
    }
}

std::size_t PressureProjection::memory_bytes () const
{
    return stencils_.capacity() * sizeof(Stencil) +
           (component_.capacity() +
            component_sizes_.capacity()) *
               sizeof(int) +
           (component_sum_.capacity() +
            correction_.capacity() + rhs_.capacity() +
            residual_.capacity() + direction_.capacity() +
            product_.capacity()) *
               sizeof(double);
}

Solver::Solver (
    Occupancy occupancy, const Configuration &config
)
    : grid_(std::move(occupancy)), dt_(config.dt),
      viscosity_dt_(config.viscosity / config.density *
                    dt_),
      dt_over_density_(dt_ / config.density),
      limit_(
          config.pressure_iterations != 0
              ? config.pressure_iterations
              : 8 * std::max(grid_.layout().extent().width,
                             grid_.layout().extent().height)
      ),
      velocity_(grid_.make_velocity()),
      advected_(grid_.make_velocity()),
      candidate_(grid_.make_velocity()),
      pressure_(grid_.layout().cells()),
      candidate_pressure_(pressure_.size()),
      projection_(grid_)
{
    validate(config);
    const auto [dx, dy] = grid_.layout().spacing();
    if (4 * (viscosity_dt_ / (dx * dx) +
             viscosity_dt_ / (dy * dy)) >
        1)
        throw ConfigurationError(
            "Timestep exceeds the diffusion limit on the "
            "supplied grid"
        );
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
    report_.courant = dt_ * (maximum[horizontal] / dx +
                             maximum[vertical] / dy);
    report_.maximum_speed = 0;
    const auto [nx, ny] = grid_.layout().extent();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (grid_.occupancy().fluid(i, j))
            {
                const auto v =
                    grid_.cell_velocity(velocity, i, j);
                report_.maximum_speed =
                    std::max(report_.maximum_speed,
                             v.x * v.x + v.y * v.y);
            }
    report_.maximum_speed =
        std::sqrt(report_.maximum_speed);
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
    report_.projection = projection_.apply(candidate_,
                                           dt_over_density_,
                                           limit_);
    report_.pressure_ms = elapsed(start);
    if (!report_.projection.converged)
        throw NumericalError(
            "Pressure projection failed to converge"
        );
    check_velocity(candidate_);
}

void Solver::initialise (
    Vec2 scale
)
{
    const auto start = Clock::now();
    report_ = {};
    candidate_ = grid_.initial_velocity(scale);
    check_velocity(candidate_);
    project();
    velocity_.swap(candidate_);
    std::ranges::fill(pressure_, 0.0);
    steps_ = 0;
    report_.accepted = true;
    report_.solver_ms = elapsed(start);
}

void Solver::advance ()
{
    const auto start = Clock::now();
    report_ = {};
    if (steps_ == std::numeric_limits<std::size_t>::max() ||
        !std::isfinite((steps_ + 1) * dt_))
        throw NumericalError(
            "Simulation time is outside the supported range"
        );
    numerical::advect(grid_, velocity_, dt_, advected_);
    numerical::diffuse(
        grid_, advected_, viscosity_dt_, candidate_
    );
    projection_.subtract_gradient(candidate_,
                                  pressure_,
                                  dt_over_density_);
    project();
    std::ranges::copy(pressure_,
                      candidate_pressure_.begin());
    projection_.add_correction(candidate_pressure_);
    if (!std::ranges::all_of(candidate_pressure_,
                             [] (double p)
                             { return std::isfinite(p); }))
        throw NumericalError("Non-finite pressure");
    velocity_.swap(candidate_);
    pressure_.swap(candidate_pressure_);
    ++steps_;
    report_.accepted = true;
    report_.solver_ms = elapsed(start);
}

std::size_t Solver::memory_bytes () const
{
    std::size_t bytes = grid_.occupancy().cells().size() +
                        projection_.memory_bytes() +
                        (pressure_.capacity() +
                         candidate_pressure_.capacity()) *
                            sizeof(double);
    for (const auto component : {horizontal, vertical})
        bytes += grid_.faces(component).open.capacity() +
                 (velocity_[component].capacity() +
                  advected_[component].capacity() +
                  candidate_[component].capacity()) *
                     sizeof(double);
    return bytes;
}
} // namespace aviator
