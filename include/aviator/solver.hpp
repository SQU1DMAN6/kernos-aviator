#pragma once

#include "aviator/cut_momentum.hpp"
#include "aviator/grid.hpp"
#include "aviator/pressure_multigrid.hpp"

#include <array>
#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

namespace aviator
{
struct Divergence
{
    double mean_abs{};
    double maximum_abs{};
    double integral_m2_s{};
};

struct ProjectionReport
{
    Divergence before, after;
    int iterations{};
    int limit{};
    double residual_pa_m2 =
        std::numeric_limits<double>::quiet_NaN();
    double initial_residual_pa_m2 =
        std::numeric_limits<double>::quiet_NaN();
    double final_residual_pa_m2 =
        std::numeric_limits<double>::quiet_NaN();
    double assembly_ms{}, operator_ms{},
        preconditioner_ms{}, vector_ms{};
    Preconditioner preconditioner{};
    double tolerance_per_s{};
    bool converged{};
};

class PressureProjection
{
  public:
    explicit PressureProjection (
        const Grid &grid,
        Preconditioner kind = Preconditioner::jacobi
    );
    ProjectionReport
    apply (Velocity &velocity,
           double dt_over_density,
           int limit,
           double *pressure_work = nullptr);
    void add_correction (std::vector<double> &pressure);
    void subtract_gradient (
        Velocity &velocity,
        const std::vector<double> &pressure,
        double dt_over_density,
        double *pressure_work = nullptr
    ) const;
    std::size_t memory_bytes () const;

  private:
    double precondition (bool initial,
                         ProjectionReport &report);
    double
    apply_stencil (std::size_t index,
                   const std::vector<double> &field) const;

    const Grid &grid_;
    std::vector<PressureRow> stencils_;
    std::vector<std::array<double, 4>> cut_weights_;
    std::vector<double> residual_scale_;
    std::optional<PressureMultigrid> multigrid_;
    double assembly_ms_{};
    std::optional<PressureRegions> regions_;
    std::vector<double> correction_, rhs_, residual_,
        direction_, product_, preconditioned_;
};

struct ChannelReport
{
    double inlet_flux{}, outlet_flux{}, backflow{},
        backflow_height{};
    Vec2 backflow_interior_momentum;
    double backflow_interior_power{};
    bool outlet_qualified = true;
    double outlet_adjacent_pressure{},
        outlet_pressure_range{};
    double outlet_pressure_change =
        std::numeric_limits<double>::quiet_NaN();
    std::size_t backflow_steps{};
    std::optional<double> mass_closure_defect,
        mass_closure_bound;
};

struct StepReport
{
    ProjectionReport projection;
    std::optional<ChannelReport> channel;
    std::optional<MomentumBalance> momentum;
    std::optional<OperatorWork> operator_work;
    double maximum_speed{};
    double courant{}, local_advective_rate{};
    double accepted_dt{}, attempted_dt{}, minimum_dt{},
        reconstruction_rate{};
    std::size_t rejected_steps{};
    std::string_view limiting_condition =
        "configured-maximum";
    std::string rejection_reason;
    double solver_ms{};
    double pressure_ms{}, momentum_ms{};
    bool accepted{};
};

class Solver
{
  public:
    explicit Solver (const Configuration &config);
    Solver (const Solver &) = delete;
    Solver &operator= (const Solver &) = delete;
    void initialise (Vec2 scale);
    void advance ();
    const Grid &grid () const
    {
        return grid_;
    }
    const Velocity &velocity () const
    {
        return velocity_;
    }
    const std::vector<double> &pressure () const
    {
        return pressure_;
    }
    const std::vector<Vec2> &wall_force () const
    {
        return wall_force_;
    }
    const StepReport &report () const
    {
        return report_;
    }
    std::size_t steps () const
    {
        return steps_;
    }
    bool initialised () const
    {
        return initialised_;
    }
    double time () const
    {
        return adaptive_ ? time_ : steps_ * maximum_dt_;
    }
    std::size_t memory_bytes () const;
    std::size_t geometry_bytes () const
    {
        return geometry_bytes_;
    }

    bool backflow_observed () const
    {
        return backflow_observed_;
    }
    double density () const
    {
        return density_;
    }
    double next_timestep () const
    {
        return next_dt_;
    }
    double last_timestep () const
    {
        return last_dt_;
    }

  private:
    void attempt_step ();
    void choose_next ();
    void check_velocity (const Velocity &velocity);
    void project ();
    void
    measure_channel (const std::vector<double> &pressure,
                     bool initial);

    void audit_momentum ();
    Grid grid_;
    CutMomentum cut_momentum_;
    double density_, viscosity_;
    Vec2 body_force_;
    std::vector<Vec2> wall_force_, candidate_wall_force_;
    double dt_, maximum_dt_, minimum_dt_, adaptive_cfl_;
    double next_dt_{}, last_dt_{}, time_{},
        next_reconstruction_rate_{};
    std::size_t rejected_steps_{};
    std::string_view next_limit_ = "configured-maximum";
    bool adaptive_;

    int limit_;
    Velocity velocity_, candidate_;
    std::vector<double> pressure_, candidate_pressure_;
    PressureProjection projection_;
    StepReport report_;
    std::size_t cut_storage_bytes_{}, geometry_bytes_{};
    std::size_t steps_{};
    std::size_t backflow_steps_{};
    bool initialised_{};
    bool backflow_observed_{};
    bool measure_work_{};
};
} // namespace aviator
