#pragma once

#include "aviator/configuration.hpp"

#include <array>
#include <span>
#include <vector>

namespace aviator
{
struct PressureRow
{
    std::array<int, 4> neighbour;
    double inverse_diagonal{};
    double anchor{};
};

// Constant prolongation within connected 2 x 2 aggregates.
// Coarse edge weights and anchors are sums of their fine
// equivalents (P^T A P).
class PressureMultigrid
{
  public:
    PressureMultigrid (
        Extent extent,
        std::span<const PressureRow> rows,
        double wx,
        double wy,
        std::span<const std::array<double, 4>> weights = {}
    );
    void apply (std::span<const double> rhs,
                std::span<double> result);
    std::size_t memory_bytes () const;

  private:
    struct Edge
    {
        int neighbour;
        double weight;
    };

    struct Node
    {
        int x, y, edge_begin;
        double anchor, inverse_diagonal;
    };

    struct Level
    {
        std::vector<Node> nodes;
        std::vector<Edge> edges;
        std::vector<int> aggregate;
        std::vector<double> rhs, correction, temporary;
    };

    static Level coarsen (Level &fine);
    static double product (const Level &level,
                           std::span<const double> values,
                           int i);
    static void smooth (Level &level, int sweeps);
    void cycle (std::size_t depth);

    std::vector<Level> levels_;
};
} // namespace aviator
