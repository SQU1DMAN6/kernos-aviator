#pragma once

#include "aviator/energy.hpp"
#include "aviator/probes.hpp"
#include "aviator/surface.hpp"

#include <deque>
#include <fstream>

namespace aviator
{
struct ForceSample
{
    std::size_t step;
    double time;
    Vec2 pressure, viscous, total;
    double dynamic_pressure, cd, cl;
    bool initial_placeholder;
};

class Measurements
{
  public:
    Measurements (const Grid &grid,
                  const Configuration &config,
                  bool desktop);
    void accepted (const Solver &solver,
                   View view,
                   bool show_probes);
    void prepare_view (const Solver &solver,
                       View view,
                       bool show_probes);
    void snapshot (std::ostream &out, const Solver &solver);
    void close ();
    std::span<const double> vorticity () const;
    std::span<const GradientSupport>
    vorticity_support () const;
    const Probes *probes () const
    {
        return probes_ ? &*probes_ : nullptr;
    }
    const std::deque<ForceSample> &forces () const
    {
        return forces_;
    }
    bool active () const;
    double calculation_ms () const
    {
        return calculation_ms_;
    }
    double output_ms () const
    {
        return output_ms_;
    }
    std::size_t memory_bytes () const;

  private:
    void calculate_field (const Solver &solver);
    void calculate_probes (const Solver &solver);
    void history_header (std::ofstream &stream,
                         const std::string &path,
                         const char *kind,
                         const char *header);
    void metadata (std::ostream &out,
                   const char *kind) const;

    const Grid &grid_;
    const Configuration &config_;
    std::optional<FlowField> field_;
    std::optional<Probes> probes_;
    std::optional<std::size_t> field_step_, probe_step_;
    std::optional<EnergyBudget> energy_;
    std::ofstream force_csv_, probe_csv_, energy_csv_;
    std::deque<ForceSample> forces_;
    bool track_forces_;
    double calculation_ms_{}, output_ms_{};
};
} // namespace aviator
