#include "aviator/output.hpp"
#include "aviator/measurements.hpp"
#include "aviator/surface.hpp"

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
void vector (
    std::ostream &out, Vec2 value
)
{
    array(out, std::array{value.x, value.y});
}

void momentum (
    std::ostream &out, const MomentumBalance &balance
)
{
    out << "{\"sweeps\":" << balance.sweeps
        << ",\"reconstructed_links\":"
        << balance.reconstructed_links;
    const auto entry = [&] (const char *name, Vec2 value)
    {
        out << ",\"" << name << "\":";
        vector(out, value);
    };
    entry("change_ns_per_m", balance.change);
    entry("advective_ns_per_m", balance.advective);
    entry("outer_viscous_ns_per_m", balance.outer_viscous);
    entry("obstacle_viscous_ns_per_m",
          balance.obstacle_viscous);
    entry("constraint_ns_per_m", balance.constraint);
    entry("body_ns_per_m", balance.body);
    entry("pressure_ns_per_m", balance.pressure);
    entry("obstacle_pressure_ns_per_m",
          balance.obstacle_pressure);
    entry("outer_pressure_ns_per_m",
          balance.outer_pressure);
    entry("row_residual_n_per_m",
          balance.maximum_row_residual);
    entry("bound_ns_per_m", balance.residual_bound);
    entry("defect_ns_per_m", balance.defect);
    out << '}';
}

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

void surface (
    std::ostream &out, const SurfaceLoads &loads
)
{
    const double missing =
        std::numeric_limits<double>::quiet_NaN();
    out << "{\"schema_version\":2,\"surface_id\":"
           "\"cylinder\","
           "\"normal_convention\":\"solid-to-fluid\","
           "\"diameter_m\":"
        << loads.diameter << ",\"reference_speed_m_s\":";
    number(out, loads.reference_speed.value_or(missing));
    out << ",\"dynamic_pressure_pa\":";
    number(out, loads.dynamic_pressure.value_or(missing));
    out << ",\"pressure_force_n_per_m\":";
    vector(out, loads.pressure_force);
    out << ",\"viscous_force_n_per_m\":";
    vector(out, loads.viscous_force);
    out << ",\"total_force_n_per_m\":";
    vector(out, loads.total_force);
    out << ",\"discrete_pressure_force_n_per_m\":";
    vector(out, loads.discrete_pressure_force);
    out << ",\"discrete_viscous_force_n_per_m\":";
    vector(out, loads.discrete_viscous_force);
    out << ",\"physical_minus_discrete_force_n_per_m\":";
    vector(out,
           {loads.total_force.x -
                loads.discrete_pressure_force.x -
                loads.discrete_viscous_force.x,
            loads.total_force.y -
                loads.discrete_pressure_force.y -
                loads.discrete_viscous_force.y});
    out << ",\"pressure_coverage\":"
        << loads.pressure_coverage
        << ",\"viscous_coverage\":"
        << loads.viscous_coverage << ",\"drag_n_per_m\":";
    number(out, loads.total_force.x);
    out << ",\"lift_n_per_m\":";
    number(out, loads.total_force.y);
    out << ",\"cd\":";
    number(out,
           loads.coefficients ? loads.coefficients->x
                              : missing);
    out << ",\"cl\":";
    number(out,
           loads.coefficients ? loads.coefficients->y
                              : missing);
    out << ",\"segments\":[";
    bool comma = false;
    for (const auto &sample : loads.samples)
    {
        if (comma)
            out << ',';
        comma = true;
        out << "{\"centre_m\":";
        vector(out, sample.centre);
        out << ",\"centroid_m\":";
        vector(out, sample.centroid);
        out << ",\"start_m\":";
        vector(out, sample.start);
        out << ",\"end_m\":";
        vector(out, sample.end);
        out << ",\"normal\":";
        vector(out, sample.normal);
        out << ",\"length_m\":" << sample.length
            << ",\"angle_rad\":" << sample.angle
            << ",\"fluid_cell\":" << sample.fluid_cell
            << ",\"pressure_pa_relative\":";
        number(out, sample.pressure);
        out << ",\"pressure_supported\":"
            << (sample.pressure_supported ? "true"
                                          : "false")
            << ",\"viscous_supported\":"
            << (sample.viscous_supported ? "true" : "false")
            << ",\"cp\":";
        number(out,
               loads.dynamic_pressure.value_or(0) > 0
                   ? sample.pressure /
                         *loads.dynamic_pressure
                   : missing);
        out << ",\"shear_pa\":";
        number(out, sample.shear);
        out << ",\"pressure_traction_pa\":";
        vector(out, sample.pressure_traction);
        out << ",\"viscous_traction_pa\":";
        vector(out, sample.viscous_traction);
        out << ",\"total_traction_pa\":";
        vector(out, sample.total_traction);
        out << '}';
    }
    out << "]}";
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
          << "\",\"geometry\":\""
          << "cut-cell"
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
    file_ << ",\"timestep_mode\":\""
          << (config.adaptive ? "adaptive" : "fixed")
          << "\",\"adaptive_cfl\":" << config.adaptive_cfl
          << ",\"body_acceleration_m_s2\":";
    vector(file_, config.body_force);
    file_ << ",\"top_wall_speed_m_s\":"
          << config.boundary.top_wall_speed;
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
          << ",\"momentum_ms\":" << report.momentum_ms
          << ",\"pressure_ms\":" << report.pressure_ms
          << ",\"solver_bytes\":" << solver.memory_bytes()
          << ",\"geometry_bytes\":"
          << solver.geometry_bytes() << ",\"courant\":";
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
    measurement("accepted_dt_s", report.accepted_dt);
    measurement("attempted_dt_s", report.attempted_dt);
    measurement("minimum_dt_s", report.minimum_dt);
    measurement("reconstructed_volume_rate_per_s",
                report.reconstruction_rate);
    measurement("local_advection_rate_per_s",
                report.local_advective_rate);
    file_ << ",\"timestep_limiter\":\""
          << report.limiting_condition
          << "\",\"rejected_steps\":"
          << report.rejected_steps
          << ",\"last_rejection_reason\":"
          << std::quoted(report.rejection_reason);
    if (flow)
    {
        file_ << ",\"outlet_qualification\":\""
              << (flow->outlet_qualified
                      ? "outflow"
                      : "backflow-exterior-unresolved")
              << "\",\"outlet_backflow_interior_momentum_n_"
                 "per_m\":";
        vector(file_, flow->backflow_interior_momentum);
        measurement("outlet_backflow_mass_kg_per_m_s",
                    solver.density() * flow->backflow);
        measurement(
            "outlet_backflow_interior_power_w_per_m",
            flow->backflow_interior_power
        );
    }
    measurement("integrated_divergence_m2_s",
                pcg.converged ? pcg.after.integral_m2_s
                              : missing);
    measurement("inlet_flux_m2_s",
                flow ? flow->inlet_flux : missing);
    measurement("outlet_flux_m2_s",
                flow ? flow->outlet_flux : missing);
    measurement("signed_flux_imbalance_m2_s", imbalance);
    measurement("flux_imbalance_m2_s", std::abs(imbalance));
    if (flow && flow->mass_closure_defect)
    {
        measurement("mass_closure_defect_m2_s",
                    *flow->mass_closure_defect);
        measurement("mass_closure_bound_m2_s",
                    *flow->mass_closure_bound);
    }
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
    if (report.momentum)
    {
        file_ << ",\"momentum\":";
        momentum(file_, *report.momentum);
    }
    if (!reason.empty())
        file_ << ",\"reason\":"
              << std::quoted(std::string(reason));
    file_ << "}\n";
}

void Diagnostics::measurement (
    const Solver &solver, const Measurements &measurements
)
{
    if (file_.is_open())
        file_ << "{\"schema_version\":2,\"event\":"
                 "\"measurement\",\"step\":"
              << solver.steps() << ",\"calculation_ms\":"
              << measurements.calculation_ms()
              << ",\"output_ms\":"
              << measurements.output_ms()
              << ",\"diagnostic_bytes\":"
              << measurements.memory_bytes() << "}\n";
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
    const Configuration &config,
    Measurements *measurements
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
    std::vector<int> solid;
    solid.reserve(grid.layout().cells());
    for (const double area : grid.geometry().volume())
        solid.push_back(area == 0);
    array(out, solid);
    out << ",\"u_m_s\":";
    face_field(out, grid, solver.velocity(), horizontal);
    out << ",\"v_m_s\":";
    face_field(out, grid, solver.velocity(), vertical);
    out << ",\"pressure_pa_relative\":";
    array(out, solver.pressure());
    const auto &geometry = grid.geometry();
    out << ",\"geometry\":\"cut-cell\",\"fluid_area_m2\":";
    array(out, geometry.volume());
    out << ",\"solid_area_m2\":";
    std::vector<double> solid_areas;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            solid_areas.push_back(geometry.solid_area(i,
                                                      j));
    array(out, solid_areas);
    for (const auto axis : {horizontal, vertical})
    {
        out << (axis == horizontal ? ",\"u_aperture_m\":"
                                   : ",\"v_aperture_m\":");
        const auto &f = grid.faces(axis);
        std::vector<double> lengths;
        for (int j = 0; j < ny + (axis == vertical); ++j)
            for (int i = 0; i < nx + (axis == horizontal);
                 ++i)
                lengths.push_back(
                    geometry.faces(axis)[f.index(i, j)]
                        .length
                );
        array(out, lengths);
    }
    out << ",\"geometry_metrics\":{\"schema_version\":1,"
           "\"minimum_fluid_area_fraction\":"
        << geometry.minimum_fraction()
        << ",\"pressure_cells_below_ten_percent\":"
        << geometry.small_cells()
        << ",\"aggregated_momentum_volumes\":"
        << geometry.attached_fragments()
        << ",\"u_group_area_m2\":";
    array(out, geometry.dual(horizontal).group_volume);
    out << ",\"v_group_area_m2\":";
    array(out, geometry.dual(vertical).group_volume);
    for (const auto axis : {horizontal, vertical})
    {
        const auto &dual = geometry.dual(axis);
        const char letter = axis == horizontal ? 'u' : 'v';
        out << ",\"" << letter << "_group_extent\":["
            << dual.extent.width << ','
            << dual.extent.height << ']';
        out << ",\"" << letter << "_fluid_area_m2\":";
        array(out, dual.volume);
        out << ",\"" << letter << "_solid_area_m2\":";
        std::vector<double> area;
        area.reserve(dual.volume.size());
        for (std::size_t f = 0; f < dual.volume.size(); ++f)
            area.push_back(geometry.dual_solid_area(axis,
                                                    f));
        array(out, area);
    }
    out << "},\"physical_model\":\"2D incompressible "
           "constant-density Newtonian fluid, stationary "
           "circular solid when present\"";
    out << ",\"timestep\":{\"mode\":\""
        << (config.adaptive ? "adaptive" : "fixed")
        << "\",\"last_accepted_s\":"
        << solver.last_timestep()
        << ",\"configured_maximum_s\":" << config.dt
        << ",\"rejected_steps\":"
        << solver.report().rejected_steps << "}"
        << ",\"outlet_backflow_observed\":"
        << (solver.backflow_observed() ? "true" : "false");
    out << ",\"surface_forces\":";
    if (config.cylinder)
        surface(out, measure_surface(solver, config));
    else
        out << "null";
    if (measurements && config.snapshot_diagnostics)
    {
        out << ",\"flow_diagnostics\":";
        measurements->snapshot(out, solver);
    }
    out << "}\n";
    out.close();
}
void save_surface_csv (
    const std::filesystem::path &path,
    const Solver &solver,
    const Configuration &config
)
{
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(path);
    out << std::setprecision(
        std::numeric_limits<double>::max_digits10
    );
    out << "surface_id,angle_rad,x_m,y_m,length_m,normal_x,"
           "normal_y,fluid_cell,"
           "pressure_pa_relative,cp,shear_pa,pressure_tx_"
           "pa,pressure_ty_pa,"
           "viscous_tx_pa,viscous_ty_pa,total_tx_pa,total_"
           "ty_pa\n";
    const auto loads = measure_surface(solver, config);
    for (const auto &sample : loads.samples)
    {
        out << "cylinder," << sample.angle << ','
            << sample.centre.x << ',' << sample.centre.y
            << ',' << sample.length << ','
            << sample.normal.x << ',' << sample.normal.y
            << ',' << sample.fluid_cell << ',';
        if (std::isfinite(sample.pressure))
            number(out, sample.pressure);
        out << ',';
        if (loads.dynamic_pressure.value_or(0) > 0 &&
            std::isfinite(sample.pressure))
            number(out,
                   sample.pressure /
                       *loads.dynamic_pressure);
        for (const double value :
             {sample.shear,
              sample.pressure_traction.x,
              sample.pressure_traction.y,
              sample.viscous_traction.x,
              sample.viscous_traction.y,
              sample.total_traction.x,
              sample.total_traction.y})
        {
            out << ',';
            if (std::isfinite(value))
                number(out, value);
        }
        out << '\n';
    }
    out.close();
}
} // namespace aviator
