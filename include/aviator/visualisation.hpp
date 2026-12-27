#pragma once

#include "aviator/framebuffer.hpp"
#include "aviator/solver.hpp"

namespace aviator
{
struct FrameStatus
{
    double frames_per_second{};
    double frame_ms{};
    bool paused{};
    bool presented{};
};

class Visualisation
{
  public:
    explicit Visualisation (const Configuration &config);
    void draw (Framebuffer &frame,
               const Solver &solver,
               View view,
               FrameStatus status) const;

  private:
    Configuration config_;
};

Trace streamline_step (const Grid &grid,
                       const Velocity &velocity,
                       Vec2 point,
                       double length);
} // namespace aviator
