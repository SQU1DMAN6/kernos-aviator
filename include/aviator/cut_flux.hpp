#pragma once

#include "aviator/cut_geometry.hpp"
#include "aviator/grid.hpp"

#include <array>

namespace aviator
{
enum class CutBoundary : std::uint8_t
{
    interior,
    wall,
    inlet,
    outlet
};

struct FluxTerm
{
    int axis{}, face{};
    double signed_length{};
};

struct DualLink
{
    int minus, plus;
    double length, distance;
    CutBoundary boundary;
    std::array<FluxTerm, 4> terms{};
    int term_count{};
    int normal_axis{};

    double flux (const Velocity &velocity) const;
};

class CutFluxes
{
  public:
    explicit CutFluxes (const CutGeometry &geometry);
    const std::vector<DualLink> &links (
        int axis
    ) const
    {
        return links_[axis];
    }
    double cell_balance (const Velocity &velocity,
                         int i,
                         int j) const;

  private:
    const CutGeometry &geometry_;
    std::array<std::vector<DualLink>, 2> links_;
};
} // namespace aviator
