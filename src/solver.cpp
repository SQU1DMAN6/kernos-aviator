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
    const auto *cut = grid.cut_geometry();
    const auto [nx, ny] = grid.layout().extent();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            if (!grid.occupancy().fluid(i, j))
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
                cut ? signed_value *
                          cut->volume()[grid.layout()
                                            .cell(i, j)]
                    : signed_value;
            result.maximum_abs =
                std::max(result.maximum_abs, value);
            ++fluid;
        }
    result.mean_abs /= fluid;
    const auto [dx, dy] = grid.layout().spacing();
    if (!cut)
        result.integral_m2_s *= dx * dy;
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
    const auto &boundary = grid.boundary();
    for (const auto component : {horizontal, vertical})
    {
        const auto &face = grid.faces(component);
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto index = face.index(i, j);
                if (face.roles[index] == FaceRole::wall)
                {
                    output[component][index] = 0;
                    continue;
                }
                if (face.roles[index] == FaceRole::inlet)
                {
                    output[component][index] =
                        grid.inlet_velocity(j);
                    continue;
                }
                if (face.roles[index] == FaceRole::outlet)
                {
                    output[component][index] =
                        input[component]
                             [face.index(i - 1, j)];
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
                    departure(point, velocity, dt),
                    boundary.periodic_x,
                    boundary.periodic_y
                );
                double sample = 0;
                if (trace.end == TraceEnd::complete ||
                    (boundary.channel &&
                     trace.end == TraceEnd::outside &&
                     (trace.point.x <= 0 ||
                      trace.point.x >=
                          grid.layout().domain().x)))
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
                if (face.roles[index] == FaceRole::wall)
                {
                    output[component][index] = 0;
                    continue;
                }
                if (face.roles[index] == FaceRole::inlet)
                {
                    output[component][index] =
                        grid.inlet_velocity(j);
                    continue;
                }
                if (face.roles[index] == FaceRole::outlet)
                    continue;
                const double value = field[index];
                const auto neighbour =
                    [&] (int x, int y, bool tangential)
                {
                    if (face.active(x, y))
                        return field[face.index(x, y)];
                    if (grid.boundary().channel &&
                        component == vertical &&
                        x == face.extent.width)
                        return value;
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
    if (grid.boundary().channel)
    {
        const auto &u = grid.faces(horizontal);
        const int end = u.extent.width - 1;
        for (int j = 0; j < u.extent.height; ++j)
            if (u.role(end, j) == FaceRole::outlet)
                output[horizontal][u.index(end, j)] =
                    output[horizontal][u.index(end - 1, j)];
    }
}
} // namespace numerical

PressureProjection::PressureProjection (
    const Grid &grid, Preconditioner kind
)
    : grid_(grid), stencils_(grid.layout().cells()),
      component_(stencils_.size(), -1),
      correction_(stencils_.size()), rhs_(stencils_.size()),
      residual_(stencils_.size()),
      direction_(stencils_.size()),
      product_(stencils_.size())
{
    const auto start = Clock::now();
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

    const auto *cut = grid.cut_geometry();
    if (cut)
    {
        cut_weights_.resize(stencils_.size());
        residual_scale_.resize(stencils_.size(), 1);
    }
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
            if (cut)
                residual_scale_[self] =
                    dx * dy / cut->volume()[self];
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
                double weight = edge < 2 ? wx_ : wy_;
                if (cut && (role == FaceRole::interior ||
                            role == FaceRole::outlet))
                {
                    const auto axis = components[edge];
                    const auto f = grid.faces(axis).index(
                        i + face_x[edge], j + face_y[edge]
                    );
                    const double aperture =
                        cut->faces(axis)[f].length;
                    weight =
                        aperture * aperture /
                        (cut->dual(axis).group_volume[f] *
                         dx * dy);
                    cut_weights_[self][edge] = weight;
                }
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
                    const double anchor =
                        cut ? weight : 2 * weight;
                    stencil.anchor += anchor;
                    diagonal += anchor;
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
            bool anchored = false, fed = false;
            for (std::size_t next = 0;
                 next < pending.size();
                 ++next)
            {
                const int p = pending[next];
                anchored |= stencils_[p].anchor > 0;
                fed |= p % nx == 0 &&
                       grid.faces(horizontal)
                               .role(0, p / nx) ==
                           FaceRole::inlet;
                for (const int neighbour :
                     stencils_[p].neighbour)
                    if (component_[neighbour] < 0)
                    {
                        component_[neighbour] = component;
                        pending.push_back(neighbour);
                    }
            }
            if (fed && !anchored)
                throw ConfigurationError(
                    "Inlet fluid region " +
                    std::to_string(component) +
                    " has no pressure outlet"
                );
            anchored_.push_back(anchored);
            component_sizes_.push_back(
                static_cast<int>(pending.size())
            );
            pending.clear();
        }
    component_sum_.resize(component_sizes_.size());
    preconditioned_.resize(stencils_.size());
    if (kind == Preconditioner::multigrid)
        multigrid_.emplace(layout.extent(),
                           stencils_,
                           wx_,
                           wy_,
                           cut_weights_);
    assembly_ms_ = elapsed(start);
}

void PressureProjection::zero_mean (
    std::vector<double> &field
)
{
    std::ranges::fill(component_sum_, 0.0);
    for (std::size_t i = 0; i < field.size(); ++i)
        if (component_[i] >= 0 && !anchored_[component_[i]])
            component_sum_[component_[i]] += field[i];
    for (std::size_t i = 0; i < component_sum_.size(); ++i)
        component_sum_[i] /= component_sizes_[i];
    for (std::size_t i = 0; i < field.size(); ++i)
        if (component_[i] >= 0 && !anchored_[component_[i]])
            field[i] -= component_sum_[component_[i]];
}

double PressureProjection::apply_stencil (
    std::size_t index, const std::vector<double> &field
) const
{
    const auto &n = stencils_[index].neighbour;
    const double centre = field[index];
    if (!cut_weights_.empty())
    {
        const auto &weights = cut_weights_[index];
        return weights[0] * (centre - field[n[0]]) +
               weights[1] * (centre - field[n[1]]) +
               weights[2] * (centre - field[n[2]]) +
               weights[3] * (centre - field[n[3]]) +
               stencils_[index].anchor * centre;
    }
    return wx_ * ((centre - field[n[0]]) +
                  (centre - field[n[1]])) +
           wy_ * ((centre - field[n[2]]) +
                  (centre - field[n[3]])) +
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

    const bool cut = grid_.cut_geometry() != nullptr;
    if (cut)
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
                component_[cell] < 0
                    ? 0
                    : -grid_.divergence(velocity, i, j) /
                          dt_over_density;
            if (cut)
                rhs_[cell] /= residual_scale_[cell];
        }
    zero_mean(rhs_);
    std::ranges::copy(rhs_, residual_.begin());
    const auto maximum_abs = [] (double a, double b)
    { return std::abs(a) < std::abs(b); };
    report.initial_residual_pa_m2 =
        std::abs(*std::ranges::max_element(rhs_,
                                           maximum_abs));
    if (cut)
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
                             (cut ? residual_scale_[i]
                                  : 1));
        }
        report.vector_ms += elapsed(vector_start);
        ++report.iterations;
        report.final_residual_pa_m2 =
            report.residual_pa_m2 = maximum_residual;
        if (maximum_residual * dt_over_density <= target)
        {
            zero_mean(correction_);
            report.final_residual_pa_m2 = 0;
            for (std::size_t i = 0; i < residual_.size();
                 ++i)
                report.final_residual_pa_m2 = std::max(
                    report.final_residual_pa_m2,
                    std::abs(
                        rhs_[i] -
                        apply_stencil(i, correction_)
                    ) * (cut ? residual_scale_[i] : 1)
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
    zero_mean(pressure);
}

void PressureProjection::subtract_gradient (
    Velocity &velocity,
    const std::vector<double> &pressure,
    double dt_over_density,
    double *pressure_work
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
                const auto role = face.roles[index];
                const auto *cut = grid_.cut_geometry();
                double face_scale = scale;
                if (cut && (role == FaceRole::interior ||
                            role == FaceRole::outlet))
                    face_scale =
                        dt_over_density *
                        cut->faces(component)[index]
                            .length /
                        cut->dual(component)
                            .group_volume[index];
                const double before =
                    velocity[component][index];
                double jump = 0;
                if (role == FaceRole::interior ||
                    role == FaceRole::periodic)
                {
                    const auto [x, y] =
                        grid_.cell_coordinates(
                            i - offset_x, j - offset_y
                        );
                    jump =
                        pressure[grid_.layout().cell(i,
                                                     j)] -
                        pressure[grid_.layout().cell(x, y)];
                    velocity[component][index] -=
                        face_scale * jump;
                }
                else if (role == FaceRole::outlet)
                {
                    const double p =
                        pressure[grid_.layout().cell(i - 1,
                                                     j)];
                    velocity[component][index] +=
                        (cut ? face_scale : 2 * scale) * p;
                    jump = -p;
                }
                if (pressure_work && cut && jump != 0)
                    *pressure_work -=
                        .5 *
                        (before +
                         velocity[component][index]) *
                        cut->faces(component)[index]
                            .length *
                        jump;
            }
    }
}

std::size_t PressureProjection::memory_bytes () const
{
    return stencils_.capacity() * sizeof(PressureRow) +
           cut_weights_.capacity() *
               sizeof(std::array<double, 4>) +
           residual_scale_.capacity() * sizeof(double) +
           anchored_.capacity() +
           (component_.capacity() +
            component_sizes_.capacity()) *
               sizeof(int) +
           (component_sum_.capacity() +
            correction_.capacity() + rhs_.capacity() +
            residual_.capacity() + direction_.capacity() +
            product_.capacity() +
            preconditioned_.capacity()) *
               sizeof(double) +
           (multigrid_ ? multigrid_->memory_bytes() : 0);
}

Solver::Solver (
    Occupancy occupancy, const Configuration &config
)
    : cut_(config.geometry == GeometryModel::cut_cell
               ? std::make_optional<CutGeometry>(
                     occupancy.layout(),
                     Circle(config.centre, config.radius)
                 )
               : std::nullopt),
      grid_(cut_ ? cut_->occupancy() : std::move(occupancy),
            config.boundary,
            cut_ ? &*cut_ : nullptr),
      density_(config.density),
      viscosity_(config.viscosity), dt_(config.dt),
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
      projection_(grid_, config.preconditioner)
{
    validate(config);
    measure_work_ =
        cut_ && (config.snapshot_diagnostics ||
                 !config.energy_history.empty());
    if (cut_)
    {
        cut_momentum_.emplace(*cut_);
        cut_storage_bytes_ = cut_->memory_bytes() +
                             cut_momentum_->memory_bytes();
    }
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
    report_.projection = projection_.apply(
        candidate_,
        dt_over_density_,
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
                flow.backflow -= dy * speed;
                flow.backflow_height += dy;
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
    if (cut_)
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
    for (const auto &arc : cut_->surface())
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
    for (int j = 0; j < ny; ++j)
        add({dy * candidate_pressure_[layout.cell(0, j)],
             0});
    for (int i = 0; i < nx; ++i)
        add({0,
             dx * candidate_pressure_[layout.cell(i, 0)]});
    for (int i = 0; i < nx; ++i)
        add({0,
             -dx *
                 candidate_pressure_[layout.cell(i,
                                                 ny - 1)]});

    balance.outer_pressure = {dt_ * force.x, dt_ * force.y};
    balance.pressure = {balance.obstacle_pressure.x +
                            balance.outer_pressure.x,
                        balance.obstacle_pressure.y +
                            balance.outer_pressure.y};
    balance.change = cut_momentum_->change(velocity_,
                                           candidate_,
                                           density_);
    const double epsilon =
        std::numeric_limits<double>::epsilon();
    for (const auto axis : {horizontal, vertical})
    {
        const auto value = [axis] (const Vec2 &v)
        { return axis == horizontal ? v.x : v.y; };
        double state_scale = 0;
        const auto &volume = cut_->dual(axis).group_volume;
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
        defect = value(balance.change) -
                 (value(balance.advective) +
                  value(balance.outer_viscous) +
                  value(balance.obstacle_viscous) +
                  value(balance.constraint) +
                  value(balance.pressure));
        if (!std::isfinite(defect) ||
            std::abs(defect) > bound)
            throw NumericalError(
                "Cut-cell coupled momentum impulse did not "
                "close"
            );
    }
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
    std::ranges::fill(candidate_pressure_, 0.0);
    measure_channel(candidate_pressure_, true);
    velocity_.swap(candidate_);
    pressure_.swap(candidate_pressure_);
    wall_force_.clear();
    initialised_ = true;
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
    if (measure_work_)
        report_.operator_work.emplace();
    if (cut_momentum_)
        report_.momentum = cut_momentum_->predict(
            velocity_,
            density_,
            viscosity_,
            dt_,
            candidate_,
            candidate_wall_force_,
            report_.operator_work ? &*report_.operator_work
                                  : nullptr
        );
    else
    {
        numerical::advect(grid_, velocity_, dt_, advected_);
        numerical::diffuse(
            grid_, advected_, viscosity_dt_, candidate_
        );
    }
    projection_.subtract_gradient(
        candidate_,
        pressure_,
        dt_over_density_,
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
    if (cut_)
        audit_momentum();
    measure_channel(candidate_pressure_, false);
    if (cut_)
        wall_force_.swap(candidate_wall_force_);
    velocity_.swap(candidate_);
    pressure_.swap(candidate_pressure_);
    ++steps_;
    report_.accepted = true;
    report_.solver_ms = elapsed(start);
}

std::size_t Solver::memory_bytes () const
{
    std::size_t bytes = cut_storage_bytes_ +
                        (wall_force_.capacity() +
                         candidate_wall_force_.capacity()) *
                            sizeof(Vec2) +
                        grid_.occupancy().cells().size() +
                        projection_.memory_bytes() +
                        (pressure_.capacity() +
                         candidate_pressure_.capacity()) *
                            sizeof(double);
    for (const auto component : {horizontal, vertical})
        bytes += grid_.faces(component).roles.capacity() +
                 (velocity_[component].capacity() +
                  advected_[component].capacity() +
                  candidate_[component].capacity()) *
                     sizeof(double);
    return bytes;
}
} // namespace aviator
