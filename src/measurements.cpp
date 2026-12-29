#include "aviator/measurements.hpp"

#include <chrono>
#include <iomanip>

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

void json_text (
    std::ostream &out, std::string_view value
)
{
    constexpr std::string_view hex = "0123456789abcdef";
    out << '"';
    for (const unsigned char c : value)
    {
        if (c < 32)
            out << "\\u00" << hex[c >> 4] << hex[c & 15];
        else
        {
            if (c == '"' || c == '\\')
                out << '\\';
            out << c;
        }
    }
    out << '"';
}

void number (
    std::ostream &out, double value, bool json
)
{
    if (std::isfinite(value))
        out << value;
    else if (json)
        out << "null";
}

void numbers (
    std::ostream &out,
    std::initializer_list<double> values,
    bool json = false
)
{
    for (const double value : values)
    {
        out << ',';
        number(out, value, json);
    }
}

constexpr std::array energy_columns{
    "stored_j_m",
    "rate_w_m",
    "inlet_w_m",
    "outlet_w_m",
    "pressure_w_m",
    "stationary_wall_w_m",
    "prescribed_work_w_m",
    "resolved_dissipation_w_m",
    "strain_coverage",
    "backflow_m2_s",
    "incoming_backflow_power_w_m",
    "resolved_residual_w_m",
    "operator_advection_w_m",
    "operator_viscosity_w_m",
    "operator_constraint_w_m",
    "operator_pressure_w_m",
    "operator_defect_w_m",
    "operator_bound_w_m",
    "body_w_m",
    "operator_body_w_m"};

std::array<double, energy_columns.size()> energy_values (
    const EnergySample &e
)
{
    const auto w =
        e.work.value_or(OperatorWork{unavailable,
                                     unavailable,
                                     unavailable,
                                     unavailable,
                                     unavailable,
                                     unavailable});
    return {e.stored,         e.rate,
            e.inlet,          e.outlet,
            e.pressure,       e.stationary_wall,
            e.prescribed,     e.dissipation,
            e.coverage,       e.backflow,
            e.backflow_power, e.resolved_residual,
            w.advection,      w.viscosity,
            w.constraint,     w.pressure,
            e.work_defect,    e.work_bound,
            e.body,           w.body};
}

void probe_json (
    std::ostream &out, const Probes &probes
)
{
    for (std::size_t k = 0; k < probes.samples().size();
         ++k)
    {
        if (k)
            out << ',';
        const auto &p = probes.locations()[k];
        const auto &s = probes.samples()[k];
        out << "{\"id\":";
        json_text(out, p.id);
        out << ",\"label\":";
        json_text(out, p.label);
        out << ",\"position_m\":[" << p.position.x << ','
            << p.position.y << "],\"status\":\""
            << probe_status_name(s.status)
            << "\",\"values\":[";
        number(out, s.u, true);
        numbers(out,
                {s.v, s.speed, s.pressure, s.vorticity},
                true);
        out << "]}";
    }
}
} // namespace

Measurements::Measurements (
    const Grid &grid,
    const Configuration &config,
    bool desktop
)
    : grid_(grid), config_(config),
      track_forces_(config.view == View::force_history ||
                    (desktop &&
                     !config.force_history.empty()))
{
    history_header(
        force_csv_,
        config.force_history,
        "forces",
        "step,time_s,status,pressure_fx_n_m,pressure_fy_n_"
        "m,viscous_fx_n_m,viscous_fy_n_m,"
        "drag_n_m,lift_n_m,dynamic_pressure_pa,cd,cl,"
        "outlet_qualified"
    );
    history_header(
        probe_csv_,
        config.probe_history,
        "probes",
        "step,time_s,id,status,u_m_s,v_m_s,speed_m_s,"
        "pressure_pa_relative,vorticity_per_s"
    );
    if (config.snapshot_diagnostics ||
        !config.energy_history.empty())
        energy_.emplace(grid, config);
    if (!config.energy_history.empty())
    {
        std::string header = "step,time_s,qualification";
        for (const char *column : energy_columns)
            header += std::string(",") + column;
        history_header(energy_csv_,
                       config.energy_history,
                       "energy",
                       header.c_str());
    }
}

void Measurements::metadata (
    std::ostream &out, const char *kind
) const
{
    out << "{\"schema_version\":1,\"app_version\":\""
        << version << "\",\"kind\":\"" << kind
        << "\",\"scenario\":\"" << scenario_name(config_)
        << "\",\"geometry\":\""
        << "cut-cell\",\"experimental_geometry\":true"
        << ",\"grid\":[" << config_.grid.width << ','
        << config_.grid.height << "],\"domain_m\":["
        << config_.domain.x << ',' << config_.domain.y
        << "],\"density_kg_m3\":" << config_.density
        << ",\"viscosity_pa_s\":" << config_.viscosity
        << ",\"dt_s\":" << config_.dt
        << ",\"timestep_mode\":\""
        << (config_.adaptive ? "adaptive" : "fixed") << '"'
        << ",\"body_acceleration_m_s2\":["
        << config_.body_force.x << ','
        << config_.body_force.y << ']'
        << ",\"top_wall_speed_m_s\":"
        << config_.boundary.top_wall_speed
        << ",\"history_every\":" << config_.history_every
        << ",\"cylinder_m\":";
    if (config_.cylinder)
        out << '[' << config_.centre.x << ','
            << config_.centre.y << ',' << config_.radius
            << ']';
    else
        out << "null";
    out << ",\"pressure_reference\":\""
        << (config_.boundary.channel ? "outlet"
                                     : "component-mean")
        << "\",\"periodic_x\":"
        << (config_.boundary.periodic_x ? "true" : "false")
        << ",\"periodic_y\":"
        << (config_.boundary.periodic_y ? "true" : "false")
        << ",\"preconditioner\":\""
        << (config_.preconditioner ==
                    Preconditioner::multigrid
                ? "multigrid"
                : "jacobi")
        << "\",\"pressure_iterations\":"
        << config_.pressure_iterations
        << ",\"initial_velocity_m_s\":["
        << config_.initial_velocity.x << ','
        << config_.initial_velocity.y
        << "],\"channel_start\":\""
        << (config_.boundary.channel_rest ? "rest"
                                          : "profile")
        << "\",\"outlet_pressure_pa\":"
        << config_.boundary.outlet_pressure
        << ",\"inlet_profile\":\""
        << (config_.boundary.inlet == Inlet::uniform
                ? "uniform"
                : "parabolic")
        << "\",\"reference_speed_m_s\":";
    number(out,
           config_.boundary.channel
               ? config_.boundary.inlet_mean
               : unavailable,
           true);
    out << ",\"probes\":[";
    bool comma = false;
    for (const auto &probe : config_.probes)
    {
        if (comma)
            out << ',';
        comma = true;
        out << "{\"id\":";
        json_text(out, probe.id);
        out << ",\"label\":";
        json_text(out, probe.label);
        const auto p = probe.cylinder_relative
                           ? Vec2{config_.centre.x +
                                      2 * config_.radius *
                                          probe.position.x,
                                  config_.centre.y +
                                      2 * config_.radius *
                                          probe.position.y}
                           : probe.position;
        out << ",\"position_m\":[" << p.x << ',' << p.y
            << "],\"enabled\":"
            << (probe.enabled ? "true" : "false") << '}';
    }
    out << "]}";
}

void Measurements::history_header (
    std::ofstream &stream,
    const std::string &path,
    const char *kind,
    const char *header
)
{
    if (path.empty())
        return;
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    stream.open(path);
    stream << std::setprecision(
                  std::numeric_limits<double>::max_digits10
              )
           << header << '\n';
    std::ofstream sidecar;
    sidecar.exceptions(std::ios::failbit |
                       std::ios::badbit);
    sidecar.open(path + ".meta.json");
    sidecar << std::setprecision(
        std::numeric_limits<double>::max_digits10
    );
    metadata(sidecar, kind);
    sidecar << '\n';
    sidecar.close();
}

void Measurements::calculate_field (
    const Solver &solver
)
{
    if (field_step_ == solver.steps())
        return;
    if (!field_)
        field_.emplace(grid_);
    field_->calculate(solver.velocity());
    field_step_ = solver.steps();
}

void Measurements::calculate_probes (
    const Solver &solver
)
{
    if (config_.probes.empty() ||
        probe_step_ == solver.steps())
        return;
    calculate_field(solver);
    if (!probes_)
        probes_.emplace(grid_, config_, *field_);
    probes_->measure(solver.velocity(),
                     solver.pressure(),
                     field_->vorticity());
    probe_step_ = solver.steps();
}

void Measurements::prepare_view (
    const Solver &solver, View view, bool show_probes
)
{
    if (view == View::force_history)
        track_forces_ = true;
    if (view == View::vorticity)
        calculate_field(solver);
    if (show_probes)
        calculate_probes(solver);
}

void Measurements::accepted (
    const Solver &solver, View view, bool show_probes
)
{
    const bool sample =
        solver.steps() % config_.history_every == 0;
    const auto start = Clock::now();
    prepare_view(solver, view, show_probes);
    if (energy_)
    {
        calculate_field(solver);
        energy_->accepted(solver, *field_);
    }
    if (sample && probe_csv_.is_open())
        calculate_probes(solver);
    std::optional<ForceSample> force;
    if (sample && config_.cylinder &&
        (track_forces_ || force_csv_.is_open()))
    {
        const auto surface =
            measure_surface(solver, config_);
        const auto c = surface.coefficients.value_or(Vec2{
            unavailable, unavailable});
        force = ForceSample{
            solver.steps(),
            solver.time(),
            surface.pressure_force,
            surface.viscous_force,
            surface.total_force,
            surface.dynamic_pressure.value_or(unavailable),
            c.x,
            c.y,
            solver.steps() == 0};
        if (track_forces_)
        {
            if (forces_.size() == 2048)
                forces_.pop_front();
            forces_.push_back(*force);
        }
    }
    calculation_ms_ = elapsed(start);
    const auto output = Clock::now();
    if (sample && force_csv_.is_open())
    {
        force_csv_ << solver.steps() << ',' << solver.time()
                   << ',';
        if (force)
        {
            force_csv_
                << (force->initial_placeholder ? "initial"
                    : std::isfinite(force->total.x) &&
                            std::isfinite(force->total.y)
                        ? "valid"
                        : "insufficient-wall-support");
            numbers(force_csv_,
                    {force->pressure.x,
                     force->pressure.y,
                     force->viscous.x,
                     force->viscous.y,
                     force->total.x,
                     force->total.y,
                     force->dynamic_pressure,
                     force->cd,
                     force->cl});
        }
        else
            force_csv_ << "no-surface,,,,,,,,,";
        force_csv_ << ','
                   << (solver.backflow_observed() ? "false"
                                                  : "true")
                   << '\n';
    }
    if (sample && probe_csv_.is_open() && probes_)
        for (std::size_t k = 0;
             k < probes_->samples().size();
             ++k)
        {
            const auto &s = probes_->samples()[k];
            probe_csv_ << solver.steps() << ','
                       << solver.time() << ','
                       << probes_->locations()[k].id << ','
                       << probe_status_name(s.status);
            numbers(
                probe_csv_,
                {s.u, s.v, s.speed, s.pressure, s.vorticity}
            );
            probe_csv_ << '\n';
        }
    if (sample && energy_csv_.is_open())
    {
        const auto &e = *energy_->latest();
        energy_csv_ << solver.steps() << ','
                    << solver.time() << ','
                    << (e.coverage < 1 ||
                                config_.boundary.channel
                            ? "resolved-terms-only"
                            : "full-domain");
        for (const auto value : energy_values(e))
        {
            energy_csv_ << ',';
            number(energy_csv_, value, false);
        }
        energy_csv_ << '\n';
    }
    output_ms_ = elapsed(output);
}

void Measurements::snapshot (
    std::ostream &out, const Solver &solver
)
{
    calculate_field(solver);
    calculate_probes(solver);
    out << "{\"metadata\":";
    metadata(out, "snapshot");
    out << ",\"step\":" << solver.steps()
        << ",\"time_s\":" << solver.time()
        << ",\"vorticity_per_s\":[";
    bool comma = false;
    for (const auto v : field_->vorticity())
    {
        if (comma)
            out << ',';
        comma = true;
        number(out, v, true);
    }
    out << "],\"vorticity_support\":[";
    comma = false;
    for (const auto support : field_->support())
    {
        if (comma)
            out << ',';
        comma = true;
        json_text(out, gradient_support_name(support));
    }
    out << "],\"probe_value_columns\":[\"u_m_s\",\"v_m_s\","
           "\"speed_m_s\","
           "\"pressure_pa_relative\",\"vorticity_per_s\"],"
           "\"probes\":[";
    if (probes_)
        probe_json(out, *probes_);
    out << "],\"energy\":";
    if (energy_ && energy_->latest())
    {
        const auto &e = *energy_->latest();
        const auto values = energy_values(e);
        out << "{\"qualification\":\""
            << (e.coverage < 1 || config_.boundary.channel
                    ? "resolved-terms-only"
                    : "full-domain")
            << '"';
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            out << ",\"" << energy_columns[i] << "\":";
            number(out, values[i], true);
        }
        out << '}';
    }
    else
        out << "null";
    out << '}';
}

std::span<const double> Measurements::vorticity () const
{
    return field_ ? std::span<const double>(
                        field_->vorticity()
                    )
                  : std::span<const double>{};
}

std::span<const GradientSupport>
Measurements::vorticity_support () const
{
    return field_ ? std::span<const GradientSupport>(
                        field_->support()
                    )
                  : std::span<const GradientSupport>{};
}

bool Measurements::active () const
{
    return energy_.has_value() || track_forces_ ||
           force_csv_.is_open() || probe_csv_.is_open() ||
           field_.has_value();
}

std::size_t Measurements::memory_bytes () const
{
    return (field_ ? field_->memory_bytes() : 0) +
           (probes_ ? probes_->memory_bytes() : 0) +
           forces_.size() * sizeof(ForceSample) +
           (energy_ ? sizeof(EnergyBudget) : 0);
}

void Measurements::close ()
{
    for (auto *stream :
         {&force_csv_, &probe_csv_, &energy_csv_})
        if (stream->is_open())
            stream->close();
}
} // namespace aviator
