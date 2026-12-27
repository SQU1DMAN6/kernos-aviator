#pragma once

#include "aviator/grid.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace aviator
{
struct Divergence
{
    double mean_abs{};
    double maximum_abs{};
};

struct ProjectionReport
{
    Divergence before, after;
    int iterations{};
    int limit{};
    double residual_pa_m2{};
    double tolerance_per_s{};
    bool converged{};
};

namespace numerical
{
void advect (const Grid &grid,
             const Velocity &input,
             double dt,
             Velocity &output);
void diffuse (const Grid &grid,
              const Velocity &input,
              double viscosity_dt,
              Velocity &output);
} // namespace numerical

class PressureProjection
{
  public:
    explicit PressureProjection (const Grid &grid);
    ProjectionReport apply (Velocity &velocity,
                            double dt_over_density,
                            int limit);
    void add_correction (std::vector<double> &pressure);
    void
    subtract_gradient (Velocity &velocity,
                       const std::vector<double> &pressure,
                       double dt_over_density) const;
    std::size_t memory_bytes () const;

  private:
    struct Stencil
    {
        std::array<int, 4> neighbour;
        double inverse_diagonal;
    };

    void zero_mean (std::vector<double> &field);
    double
    apply_stencil (std::size_t index,
                   const std::vector<double> &field) const;

    const Grid &grid_;
    std::vector<Stencil> stencils_;
    std::vector<int> component_;
    std::vector<int> component_sizes_;
    std::vector<double> component_sum_, correction_, rhs_,
        residual_, direction_, product_;
    double wx_, wy_;
};

struct StepReport
{
    ProjectionReport projection;
    double maximum_speed{};
    double courant{};
    double solver_ms{};
    double pressure_ms{};
    bool accepted{};
};

class Solver
{
  public:
    Solver (Occupancy occupancy,
            const Configuration &config);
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
    const StepReport &report () const
    {
        return report_;
    }
    std::size_t steps () const
    {
        return steps_;
    }
    double time () const
    {
        return steps_ * dt_;
    }
    std::size_t memory_bytes () const;

  private:
    void check_velocity (const Velocity &velocity);
    void project ();

    Grid grid_;
    double dt_, viscosity_dt_, dt_over_density_;
    int limit_;
    Velocity velocity_, advected_, candidate_;
    std::vector<double> pressure_, candidate_pressure_;
    PressureProjection projection_;
    StepReport report_;
    std::size_t steps_{};
};
} // namespace aviator
