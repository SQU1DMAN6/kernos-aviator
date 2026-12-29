#pragma once

#include "aviator/cut_geometry.hpp"

#include <array>
#include <cmath>
#include <memory>
#include <vector>

namespace aviator
{
enum Component
{
    horizontal,
    vertical
};

enum class FaceRole : std::uint8_t
{
    wall,
    interior,
    inlet,
    outlet,
    periodic
};

struct FaceLayout
{
    Extent extent;
    Vec2 offset;
    bool periodic_x, periodic_y;
    std::vector<FaceRole> roles;
    std::size_t index (int i, int j) const;
    bool active (int i, int j) const;
    FaceRole role (int i, int j) const;
};

using Velocity = std::array<std::vector<double>, 2>;

class WallReconstruction;

class Grid
{
  public:
    explicit Grid (CutGeometry geometry);
    Grid (GridLayout layout,
          Boundary boundary = {},
          std::optional<Circle> cylinder = {});
    ~Grid ();
    const WallReconstruction *wall () const
    {
        return wall_.get();
    }
    const CutGeometry &geometry () const
    {
        return geometry_;
    }
    const GridLayout &layout () const
    {
        return geometry_.layout();
    }
    const FaceLayout &faces (
        Component component
    ) const
    {
        return faces_[component];
    }
    const Boundary &boundary () const
    {
        return geometry_.boundary();
    }
    std::array<int, 2> cell_coordinates (int i,
                                         int j) const;
    bool fluid (int i, int j) const;
    double inlet_velocity (int j) const;
    Velocity make_velocity () const;
    Velocity initial_velocity (Vec2 scale) const;
    double divergence (const Velocity &velocity,
                       int i,
                       int j) const;
    Vec2 cell_velocity (const Velocity &velocity,
                        int i,
                        int j) const;
    double sample_component (const Velocity &velocity,
                             Component component,
                             Vec2 point) const;
    Vec2 sample_velocity (const Velocity &velocity,
                          Vec2 point) const;

  private:
    CutGeometry geometry_;
    std::unique_ptr<WallReconstruction> wall_;
    double inlet_scale_{};
    std::array<FaceLayout, 2> faces_;
};

namespace numerical
{
template <typename Sample>
double bilinear (
    Vec2 at, const Sample &sample
)
{
    const int i = static_cast<int>(std::floor(at.x));
    const int j = static_cast<int>(std::floor(at.y));
    const double s = at.x - i;
    const double t = at.y - j;
    return std::lerp(
        std::lerp(sample(i, j), sample(i + 1, j), s),
        std::lerp(sample(i, j + 1),
                  sample(i + 1, j + 1),
                  s),
        t
    );
}

} // namespace numerical
} // namespace aviator
