#include "aviator/output.hpp"

#include <iomanip>
#include <limits>

namespace aviator
{
namespace
{
void number (
    std::ostream &out, double value
)
{
    if (std::isfinite(value))
        out << value;
    else
        out << "null";
}

template <typename Values>
void array (
    std::ostream &out, const Values &values
)
{
    out << '[';
    bool comma = false;
    for (const auto value : values)
    {
        if (comma)
            out << ',';
        number(out, value);
        comma = true;
    }
    out << ']';
}
constexpr int schema_version = 2;

const char *preconditioner_name (
    Preconditioner kind
)
{
    return kind == Preconditioner::multigrid ? "multigrid"
                                             : "jacobi";
}

void boundaries (
    std::ostream &out, const Boundary &boundary
)
{
    const auto x =
        boundary.periodic_x ? "periodic" : "wall";
    const auto y =
        boundary.periodic_y ? "periodic" : "wall";
    out << ",\"boundaries\":{\"west\":\""
        << (boundary.channel ? "inlet" : x)
        << "\",\"east\":\""
        << (boundary.channel ? "pressure-outlet" : x)
        << "\",\"south\":\"" << y << "\",\"north\":\"" << y
        << "\"},\"pressure_reference\":\""
        << (boundary.channel ? "outlet" : "component-mean")
        << "\""
        << ",\"outlet_pressure_pa\":";
    if (boundary.channel)
        number(out, boundary.outlet_pressure);
    else
        out << "null";
}

void face_field (
    std::ostream &out,
    const Grid &grid,
    const Velocity &velocity,
    Component component
)
{
    const auto &face = grid.faces(component);
    const auto [nx, ny] = grid.layout().extent();
    out << '[';
    for (int j = 0; j < ny + (component == vertical); ++j)
        for (int i = 0; i < nx + (component == horizontal);
             ++i)
        {
            if (i || j)
                out << ',';
            number(out,
                   velocity[component][face.index(i, j)]);
        }
    out << ']';
}

} // namespace

Diagnostics::Diagnostics (
    const std::string &path
)
{
    if (path.empty())
        return;
    file_.exceptions(std::ios::failbit | std::ios::badbit);
    file_.open(path);
    file_ << std::setprecision(
        std::numeric_limits<double>::max_digits10
    );
}

void Diagnostics::run (
    const Configuration &config, std::string_view display
)
{
    if (!file_.is_open())
        return;
    file_ << "{\"event\":\"run\",\"schema_version\":"
          << schema_version << ",\"version\":\"" << version
          << "\",\"display\":\"" << display
          << "\",\"scenario\":\"" << scenario_name(config)
          << "\",\"grid\":[" << config.grid.width << ','
          << config.grid.height << "],\"domain_m\":["
          << config.domain.x << ',' << config.domain.y
          << "],\"rho_kg_m3\":" << config.density
          << ",\"mu_pa_s\":" << config.viscosity
          << ",\"dt_s\":" << config.dt
          << ",\"initial_velocity_m_s\":["
          << config.initial_velocity.x << ','
          << config.initial_velocity.y
          << "],\"cylinder_m\":[" << config.centre.x << ','
          << config.centre.y << ',' << config.radius
          << "],\"reynolds\":";
    if (config.cylinder && config.viscosity > 0)
        number(
            file_,
            (config.boundary.channel
                 ? config.boundary.inlet_mean
                 : std::hypot(config.initial_velocity.x,
                              config.initial_velocity.y)) *
                (2 * config.radius) /
                (config.viscosity / config.density)
        );
    else
        file_ << "null";
    file_ << ",\"framebuffer\":["
          << config.framebuffer.width << ','
          << config.framebuffer.height
          << "],\"speed_range_m_s\":" << config.speed_range
          << ",\"pressure_range_pa\":"
          << config.pressure_range
          << ",\"vector_interval\":"
          << config.vector_interval
          << ",\"pressure_iteration_override\":"
          << config.pressure_iterations
          << ",\"pressure_preconditioner\":\""
          << preconditioner_name(config.preconditioner)
          << "\",\"inlet_profile\":";
    if (config.boundary.channel)
        file_ << '\"'
              << (config.boundary.inlet == Inlet::uniform
                      ? "uniform"
                      : "parabolic")
              << '\"';
    else
        file_ << "null";
    file_ << ",\"inlet_mean_m_s\":";
    number(file_,
           config.boundary.channel
               ? config.boundary.inlet_mean
               : std::numeric_limits<double>::quiet_NaN());
    boundaries(file_, config.boundary);
    file_ << "}\n";
}

void Diagnostics::step (
    const Solver &solver,
    std::string_view event,
    std::string_view reason
)
{
    if (!file_.is_open())
        return;
    const auto &report = solver.report();
    const auto &pcg = report.projection;
    file_ << "{\"schema_version\":" << schema_version
          << ",\"event\":\"" << event
          << "\",\"step\":" << solver.steps()
          << ",\"time_s\":" << solver.time()
          << ",\"accepted\":" << std::boolalpha
          << report.accepted
          << ",\"converged\":" << pcg.converged
          << ",\"iterations\":" << pcg.iterations
          << ",\"iteration_limit\":" << pcg.limit
          << ",\"solver_ms\":" << report.solver_ms
          << ",\"pressure_ms\":" << report.pressure_ms
          << ",\"solver_bytes\":" << solver.memory_bytes()
          << ",\"courant\":";
    number(file_, report.courant);
    file_ << ",\"speed_max_m_s\":";
    number(file_, report.maximum_speed);
    file_ << ",\"before_max_per_s\":";
    number(file_, pcg.before.maximum_abs);
    file_ << ",\"divergence_mean_per_s\":";
    number(file_,
           pcg.converged
               ? pcg.after.mean_abs
               : std::numeric_limits<double>::quiet_NaN());
    file_ << ",\"divergence_max_per_s\":";
    number(file_,
           pcg.converged
               ? pcg.after.maximum_abs
               : std::numeric_limits<double>::quiet_NaN());
    file_ << ",\"residual_pa_m2\":";
    number(file_, pcg.residual_pa_m2);
    file_ << ",\"target_per_s\":";
    number(file_, pcg.tolerance_per_s);
    file_ << ",\"pressure_preconditioner\":\""
          << preconditioner_name(pcg.preconditioner) << '\"'
          << ",\"pressure_initial_residual_pa_m2\":";
    number(file_, pcg.initial_residual_pa_m2);
    file_ << ",\"pressure_final_residual_pa_m2\":";
    number(file_, pcg.final_residual_pa_m2);
    file_ << ",\"pressure_relative_residual\":";
    number(file_,
           pcg.initial_residual_pa_m2 > 0
               ? pcg.final_residual_pa_m2 /
                     pcg.initial_residual_pa_m2
               : pcg.initial_residual_pa_m2);
    file_ << ",\"pressure_assembly_ms\":" << pcg.assembly_ms
          << ",\"pressure_operator_ms\":" << pcg.operator_ms
          << ",\"pressure_preconditioner_ms\":"
          << pcg.preconditioner_ms
          << ",\"pressure_vector_ms\":" << pcg.vector_ms;
    const double missing =
        std::numeric_limits<double>::quiet_NaN();
    const auto *flow = report.channel && report.accepted
                           ? &*report.channel
                           : nullptr;
    const double imbalance =
        flow ? flow->outlet_flux - flow->inlet_flux
             : missing;
    const auto measurement =
        [&] (const char *name, double value)
    {
        file_ << ",\"" << name << "\":";
        number(file_, value);
    };
    measurement("integrated_divergence_m2_s",
                pcg.converged ? pcg.after.integral_m2_s
                              : missing);
    measurement("inlet_flux_m2_s",
                flow ? flow->inlet_flux : missing);
    measurement("outlet_flux_m2_s",
                flow ? flow->outlet_flux : missing);
    measurement("signed_flux_imbalance_m2_s", imbalance);
    measurement("flux_imbalance_m2_s", std::abs(imbalance));
    measurement("relative_flux_imbalance",
                flow && flow->inlet_flux > 0
                    ? std::abs(imbalance) / flow->inlet_flux
                    : missing);
    measurement("outlet_backflow_m2_s",
                flow ? flow->backflow : missing);
    measurement("outlet_backflow_height_m",
                flow ? flow->backflow_height : missing);
    measurement(
        "outlet_backflow_steps",
        flow ? static_cast<double>(flow->backflow_steps)
             : missing
    );
    measurement("outlet_adjacent_pressure_pa_relative",
                flow ? flow->outlet_adjacent_pressure
                     : missing);
    measurement("outlet_adjacent_pressure_range_pa",
                flow ? flow->outlet_pressure_range
                     : missing);
    measurement(
        "outlet_adjacent_pressure_max_step_change_pa",
        flow ? flow->outlet_pressure_change : missing
    );
    if (!reason.empty())
        file_ << ",\"reason\":"
              << std::quoted(std::string(reason));
    file_ << "}\n";
}

const char *view_name (
    View view
)
{
    switch (view)
    {
    case View::velocity:
        return "velocity";
    case View::vectors:
        return "vectors";
    case View::streamlines:
        return "streamlines";
    case View::pressure:
        return "pressure";
    }
    return "unknown";
}

void Diagnostics::frame (
    const Solver &solver,
    View view,
    Extent window,
    double rendering_ms,
    double presentation_ms,
    double work_ms,
    double dropped_seconds
)
{
    if (file_.is_open())
        file_ << "{\"schema_version\":" << schema_version
              << ",\"event\":\"frame\",\"step\":"
              << solver.steps() << ",\"view\":\""
              << view_name(view) << "\",\"window\":["
              << window.width << ',' << window.height
              << "],\"render_ms\":" << rendering_ms
              << ",\"present_ms\":" << presentation_ms
              << ",\"work_ms\":" << work_ms
              << ",\"dropped_s\":" << dropped_seconds
              << "}\n";
}

void Diagnostics::close ()
{
    if (file_.is_open())
        file_.close();
}

void save_snapshot (
    const std::filesystem::path &path,
    const Solver &solver,
    const Configuration &config
)
{
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(path);
    const auto &grid = solver.grid();
    const auto [nx, ny] = grid.layout().extent();
    const auto [dx, dy] = grid.layout().spacing();
    out << std::setprecision(
               std::numeric_limits<double>::max_digits10
           )
        << "{\"schema_version\":" << schema_version
        << ",\"grid\":[" << nx << ',' << ny
        << "],\"spacing_m\":[" << dx << ',' << dy
        << "],\"step\":" << solver.steps()
        << ",\"time_s\":" << solver.time()
        << ",\"scenario\":\"" << scenario_name(config)
        << "\",\"dt_s\":" << config.dt
        << ",\"rho_kg_m3\":" << config.density
        << ",\"mu_pa_s\":" << config.viscosity
        << ",\"pressure_preconditioner\":\""
        << preconditioner_name(config.preconditioner)
        << "\",\"u_extent\":[" << nx + 1 << ',' << ny
        << "],\"v_extent\":[" << nx << ',' << ny + 1 << ']';
    boundaries(out, grid.boundary());
    out << ",\"solid\":";
    array(out, grid.occupancy().cells());
    out << ",\"u_m_s\":";
    face_field(out, grid, solver.velocity(), horizontal);
    out << ",\"v_m_s\":";
    face_field(out, grid, solver.velocity(), vertical);
    out << ",\"pressure_pa_relative\":";
    array(out, solver.pressure());
    out << "}\n";
    out.close();
}
} // namespace aviator
