#pragma once

#include "aviator/flow_field.hpp"
#include "aviator/solver.hpp"

namespace aviator
{
struct EnergySample
{
    double stored{}, rate = unavailable;
    double inlet{}, outlet{}, pressure{}, stationary_wall{};
    double prescribed = unavailable, dissipation{},
           coverage{};
    double backflow{}, backflow_power = unavailable;
    double resolved_residual = unavailable,
           work_defect = unavailable;
    double work_bound = unavailable;
    std::optional<OperatorWork> work;
};

class EnergyBudget
{
  public:
    EnergyBudget (const Grid &grid,
                  const Configuration &config);
    EnergySample measure (const Velocity &velocity,
                          std::span<const double> pressure,
                          const FlowField &field) const;
    void accepted (const Solver &solver,
                   const FlowField &field);
    const std::optional<EnergySample> &latest () const
    {
        return previous_;
    }
    std::size_t memory_bytes () const;

  private:
    const Grid &grid_;
    double density_, viscosity_, dt_;
    std::array<std::vector<double>, 2> volume_;
    std::optional<EnergySample> previous_;
};
} // namespace aviator
