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
    file_ << "{\"event\":\"run\",\"version\":\"0.0.1\","
             "\"display\":\""
          << display << "\",\"scenario\":\""
          << (config.cylinder ? "cylinder" : "empty")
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
        number(file_,
               std::hypot(config.initial_velocity.x,
                          config.initial_velocity.y) *
                   (2 * config.radius) /
                   (config.viscosity / config.density));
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
          << config.pressure_iterations << "}\n";
}

void Diagnostics::step (
    const Solver &solver, std::string_view event
)
{
    if (!file_.is_open())
        return;
    const auto &report = solver.report();
    const auto &pcg = report.projection;
    file_ << "{\"event\":\"" << event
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
        file_ << "{\"event\":\"frame\",\"step\":"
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
    const std::filesystem::path &path, const Solver &solver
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
        << "{\"grid\":[" << nx << ',' << ny
        << "],\"spacing_m\":[" << dx << ',' << dy
        << "],\"step\":" << solver.steps()
        << ",\"time_s\":" << solver.time() << ",\"solid\":";
    array(out, grid.occupancy().cells());
    out << ",\"u_m_s\":";
    array(out, solver.velocity()[horizontal]);
    out << ",\"v_m_s\":";
    array(out, solver.velocity()[vertical]);
    out << ",\"pressure_pa_relative\":";
    array(out, solver.pressure());
    out << "}\n";
    out.close();
}
} // namespace aviator
