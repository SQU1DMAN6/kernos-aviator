#pragma once

#include "aviator/flow_field.hpp"

namespace aviator
{
enum class ProbeStatus
{
    valid,
    outside_domain,
    inside_solid,
    insufficient_support,
    disabled
};
const char *probe_status_name (ProbeStatus status);

struct ProbeSample
{
    ProbeStatus status = ProbeStatus::insufficient_support;
    double u = unavailable, v = unavailable,
           speed = unavailable;
    double pressure = unavailable, vorticity = unavailable;
};

struct ProbeLocation
{
    std::string id, label;
    Vec2 position;
};

class Probes
{
  public:
    Probes (const Grid &grid,
            const Configuration &config,
            const FlowField &field);
    void measure (const Velocity &velocity,
                  std::span<const double> pressure,
                  std::span<const double> vorticity);
    const std::vector<ProbeLocation> &locations () const
    {
        return locations_;
    }
    const std::vector<ProbeSample> &samples () const
    {
        return samples_;
    }
    std::size_t memory_bytes () const;

  private:
    struct Stencil
    {
        std::array<std::size_t, 4> index{};
        std::array<double, 4> weight{};
        bool valid{};
        double
        evaluate (std::span<const double> values) const;
    };
    struct Support
    {
        ProbeStatus status;
        std::array<Stencil, 4> fields{};
    };
    std::vector<ProbeLocation> locations_;
    std::vector<Support> support_;
    std::vector<ProbeSample> samples_;
};
} // namespace aviator
