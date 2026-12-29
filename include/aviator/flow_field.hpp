#pragma once

#include "aviator/grid.hpp"

#include <limits>

namespace aviator
{
inline constexpr double unavailable =
    std::numeric_limits<double>::quiet_NaN();

bool regular_velocity_face (const Grid &grid,
                            Component component,
                            int i,
                            int j);

bool regular_fluid_cell (const Grid &grid, int i, int j);

// Corner derivatives use native face samples. A cell
// receives the average of its four corners only when all
// four are supported.
enum class GradientSupport : std::uint8_t
{
    unavailable,
    interior,
    wall_reconstructed
};
const char *gradient_support_name (GradientSupport support);

class FlowField
{
  public:
    explicit FlowField (const Grid &grid);
    void calculate (const Velocity &velocity);
    const std::vector<double> &vorticity () const
    {
        return vorticity_;
    }
    const std::vector<double> &cross_strain () const
    {
        return cross_strain_;
    }
    bool supported (int i, int j) const;
    const std::vector<GradientSupport> &support () const
    {
        return support_;
    }
    const std::vector<Vec2> &wall_normal_strain () const
    {
        return wall_normal_strain_;
    }
    std::size_t memory_bytes () const;

  private:
    const Grid &grid_;
    std::vector<std::uint8_t> corners_;
    std::vector<Vec2> derivatives_;
    std::vector<double> vorticity_, cross_strain_;
    std::vector<GradientSupport> support_;
    struct WallCell
    {
        std::size_t index, arc;
        Vec2 point;
    };
    std::vector<WallCell> wall_cells_;
    std::vector<Vec2> wall_normal_strain_;
};
} // namespace aviator
