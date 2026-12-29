#include "aviator/pressure_multigrid.hpp"

#include <algorithm>
#include <ranges>
#include <tuple>

namespace aviator
{
PressureRegions::PressureRegions (
    std::span<const PressureRow> rows,
    std::span<const std::uint8_t> active,
    std::span<const std::uint8_t> fed
)
    : component_(rows.size(), -1)
{
    std::vector<int> pending;
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
        if (!active[i] || component_[i] >= 0)
            continue;
        const int region = static_cast<int>(sizes_.size());
        component_[i] = region;
        pending.push_back(static_cast<int>(i));
        bool anchor = false, inlet = false;
        for (std::size_t k = 0; k < pending.size(); ++k)
        {
            const int cell = pending[k];
            anchor |= rows[cell].anchor > 0;
            inlet |= fed[cell] != 0;
            for (const auto neighbour :
                 rows[cell].neighbour)
                if (active[neighbour] &&
                    component_[neighbour] < 0)
                {
                    component_[neighbour] = region;
                    pending.push_back(neighbour);
                }
        }
        if (inlet && !anchor)
            throw ConfigurationError(
                "Inlet fluid region " +
                std::to_string(region) +
                " has no pressure outlet"
            );
        anchored_.push_back(anchor);
        sizes_.push_back(static_cast<int>(pending.size()));
        pending.clear();
    }
    sums_.resize(sizes_.size());
}

void PressureRegions::remove_component_means (
    std::span<double> values
)
{
    std::ranges::fill(sums_, 0.);
    for (std::size_t i = 0; i < values.size(); ++i)
        if (component_[i] >= 0 && !anchored_[component_[i]])
            sums_[component_[i]] += values[i];
    for (std::size_t i = 0; i < sums_.size(); ++i)
        sums_[i] /= sizes_[i];
    for (std::size_t i = 0; i < values.size(); ++i)
        if (component_[i] >= 0 && !anchored_[component_[i]])
            values[i] -= sums_[component_[i]];
}

std::size_t PressureRegions::memory_bytes () const
{
    return (component_.capacity() + sizes_.capacity()) *
               sizeof(int) +
           anchored_.capacity() +
           sums_.capacity() * sizeof(double);
}

PressureMultigrid::PressureMultigrid (
    Extent extent,
    std::span<const PressureRow> rows,
    std::span<const std::array<double, 4>> weights
)
{
    Level fine;
    fine.nodes.reserve(rows.size() + 1);
    for (int i = 0; i < static_cast<int>(rows.size()); ++i)
    {
        const auto &row = rows[i];
        fine.nodes.push_back(
            {i % extent.width,
             i / extent.width,
             static_cast<int>(fine.edges.size()),
             row.anchor,
             row.inverse_diagonal}
        );
        for (int edge = 0; edge < 4; ++edge)
            if (row.neighbour[edge] != i)
                fine.edges.push_back({row.neighbour[edge],
                                      weights[i][edge]});
    }
    fine.nodes.push_back(
        {0, 0, static_cast<int>(fine.edges.size()), 0, 0}
    );
    levels_.push_back(std::move(fine));
    while (levels_.back().nodes.size() > 33)
    {
        auto coarse = coarsen(levels_.back());
        if (coarse.nodes.size() >=
            levels_.back().nodes.size())
        {
            levels_.back().aggregate.clear();
            break;
        }
        levels_.push_back(std::move(coarse));
    }
    for (auto &level : levels_)
    {
        const auto count = level.nodes.size() - 1;
        level.rhs.resize(count);
        level.correction.resize(count);
        level.temporary.resize(count);
    }
}

PressureMultigrid::Level PressureMultigrid::coarsen (
    Level &fine
)
{
    Level coarse;
    const int count =
        static_cast<int>(fine.nodes.size()) - 1;
    fine.aggregate.assign(count, -1);
    for (int i = 0; i < count; ++i)
    {
        if (fine.nodes[i].inverse_diagonal == 0 ||
            fine.aggregate[i] >= 0)
            continue;

        const int id =
            static_cast<int>(coarse.nodes.size());
        const int x = fine.nodes[i].x / 2;
        const int y = fine.nodes[i].y / 2;
        coarse.nodes.push_back({x, y, 0, 0, 0});
        // A block can contain more than four nodes at
        // coarser levels when several disconnected parts of
        // a finer block occupy one coordinate.
        std::vector<int> pending{i};
        fine.aggregate[i] = id;
        for (std::size_t next = 0; next < pending.size();
             ++next)
        {
            const int cell = pending[next];
            coarse.nodes[id].anchor +=
                fine.nodes[cell].anchor;
            for (int e = fine.nodes[cell].edge_begin;
                 e < fine.nodes[cell + 1].edge_begin;
                 ++e)
            {
                const int n = fine.edges[e].neighbour;
                if (fine.aggregate[n] < 0 &&
                    fine.nodes[n].x / 2 == x &&
                    fine.nodes[n].y / 2 == y)
                {
                    fine.aggregate[n] = id;
                    pending.push_back(n);
                }
            }
        }
    }

    std::vector<std::tuple<int, int, double>> edges;
    for (int i = 0; i < count; ++i)
        for (int e = fine.nodes[i].edge_begin;
             e < fine.nodes[i + 1].edge_begin;
             ++e)
        {
            const auto edge = fine.edges[e];
            const int a = fine.aggregate[i];
            const int b = fine.aggregate[edge.neighbour];
            if (a != b)
                edges.emplace_back(a, b, edge.weight);
        }
    std::ranges::sort(edges);
    auto edge = edges.begin();
    for (int i = 0;
         i < static_cast<int>(coarse.nodes.size());
         ++i)
    {
        auto &node = coarse.nodes[i];
        node.edge_begin =
            static_cast<int>(coarse.edges.size());
        double diagonal = node.anchor;
        while (edge != edges.end() &&
               std::get<0>(*edge) == i)
        {
            const int neighbour = std::get<1>(*edge);
            double weight = 0;
            do
            {
                weight += std::get<2>(*edge);
                ++edge;
            } while (edge != edges.end() &&
                     std::get<0>(*edge) == i &&
                     std::get<1>(*edge) == neighbour);
            coarse.edges.push_back({neighbour, weight});
            diagonal += weight;
        }
        node.inverse_diagonal =
            diagonal > 0 ? 1 / diagonal : 0;
    }
    coarse.nodes.push_back(
        {0, 0, static_cast<int>(coarse.edges.size()), 0, 0}
    );
    return coarse;
}

double PressureMultigrid::product (
    const Level &level,
    std::span<const double> values,
    int i
)
{
    const double centre = values[i];
    double result = level.nodes[i].anchor * centre;
    for (int e = level.nodes[i].edge_begin;
         e < level.nodes[i + 1].edge_begin;
         ++e)
    {
        const auto edge = level.edges[e];
        result +=
            edge.weight * (centre - values[edge.neighbour]);
    }
    return result;
}

void PressureMultigrid::smooth (
    Level &level, int sweeps
)
{
    for (int sweep = 0; sweep < sweeps; ++sweep)
    {
        for (int i = 0;
             i < static_cast<int>(level.rhs.size());
             ++i)
            level.temporary[i] =
                level.correction[i] +
                (2.0 / 3.0) *
                    level.nodes[i].inverse_diagonal *
                    (level.rhs[i] -
                     product(level, level.correction, i));
        level.correction.swap(level.temporary);
    }
}

void PressureMultigrid::cycle (
    std::size_t depth
)
{
    auto &fine = levels_[depth];
    std::ranges::fill(fine.correction, 0.0);
    if (depth + 1 == levels_.size())
    {
        // Fixed polynomial solve on the pressure quotient.
        // A constant mode has no edge gradient and isolated
        // zero rows have zero correction.
        smooth(fine, 24);
        return;
    }

    smooth(fine, 1);
    auto &coarse = levels_[depth + 1];
    std::ranges::fill(coarse.rhs, 0.0);
    for (int i = 0; i < static_cast<int>(fine.rhs.size());
         ++i)
        if (const int a = fine.aggregate[i]; a >= 0)
            coarse.rhs[a] +=
                fine.rhs[i] -
                product(fine, fine.correction, i);
    cycle(depth + 1);
    for (std::size_t i = 0; i < fine.rhs.size(); ++i)
        if (const int a = fine.aggregate[i]; a >= 0)
            fine.correction[i] += coarse.correction[a];
    smooth(fine, 1);
}

void PressureMultigrid::apply (
    std::span<const double> rhs, std::span<double> result
)
{
    std::ranges::copy(rhs, levels_.front().rhs.begin());
    cycle(0);
    std::ranges::copy(levels_.front().correction,
                      result.begin());
}

std::size_t PressureMultigrid::memory_bytes () const
{
    std::size_t bytes = levels_.capacity() * sizeof(Level);
    for (const auto &level : levels_)
        bytes += level.nodes.capacity() * sizeof(Node) +
                 level.edges.capacity() * sizeof(Edge) +
                 level.aggregate.capacity() * sizeof(int) +
                 (level.rhs.capacity() +
                  level.correction.capacity() +
                  level.temporary.capacity()) *
                     sizeof(double);
    return bytes;
}
} // namespace aviator
