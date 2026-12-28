#pragma once

#include "aviator/solver.hpp"

#include <filesystem>
#include <fstream>
#include <string_view>

namespace aviator
{
class Measurements;
class Diagnostics
{
  public:
    explicit Diagnostics (const std::string &path);
    void run (const Configuration &config,
              std::string_view display);
    void step (const Solver &solver,
               std::string_view event,
               std::string_view reason = {});
    void measurement (const Solver &solver,
                      const Measurements &measurements);
    void frame (const Solver &solver,
                View view,
                Extent window,
                double rendering_ms,
                double presentation_ms,
                double work_ms,
                double dropped_seconds);
    void close ();

  private:
    std::ofstream file_;
};

void save_snapshot (const std::filesystem::path &path,
                    const Solver &solver,
                    const Configuration &config,
                    Measurements *measurements = nullptr);
void save_surface_csv (const std::filesystem::path &path,
                       const Solver &solver,
                       const Configuration &config);
} // namespace aviator
