#pragma once

#include "aviator/grid.hpp"

namespace aviator
{
struct VelocityGradient
{
    Vec2 u, v; // Gradients of horizontal and vertical
               // velocity in world coordinates.
};

struct WallPressure
{
    double value;
    Vec2 gradient;
};

class WallReconstruction
{
  public:
    explicit WallReconstruction (const Grid &grid);
    std::optional<VelocityGradient>
    gradient (std::size_t arc,
              Vec2 point,
              const Velocity &velocity) const;
    std::optional<WallPressure>
    pressure (std::size_t arc,
              std::span<const double> cells) const;
    bool supported (std::size_t arc) const;
    std::size_t nearest_arc (Vec2 point) const;
    std::size_t memory_bytes () const;

  private:
    struct Term
    {
        std::size_t index;
        std::array<double, 3> weights;
    };
    using Fit = std::vector<Term>;
    const CutGeometry &geometry_;
    double scale_;
    std::vector<std::array<Fit, 3>> fits_;
};

Vec2 viscous_traction (VelocityGradient gradient,
                       Vec2 normal,
                       double viscosity);
} // namespace aviator
