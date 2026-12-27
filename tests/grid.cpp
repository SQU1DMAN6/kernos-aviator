#include "aviator/grid.hpp"
#include "check.hpp"

#include <algorithm>
#include <iostream>

using namespace aviator;

int main ()
{
    const GridLayout layout({26, 18}, {4, 2.25});
    const Grid free{Occupancy(layout)};
    const Grid masked(project(Circle({1.25, 1.125}, 0.3),
                              layout));
    const auto initial = free.initial_velocity({0.4, 0});
    const auto velocity = masked.initial_velocity({0.4, 0});
    check(velocity[horizontal].size() == 27 * 18 &&
              velocity[vertical].size() == 26 * 19,
          "MAC face dimensions");
    check(masked.layout().cell(25, 17) == 26 * 18 - 1,
          "x-fast cell indexing");
    const auto [nx, ny] = layout.extent();
    double maximum_divergence = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            maximum_divergence = std::max(
                maximum_divergence,
                std::abs(free.divergence(initial, i, j))
            );
    check(
        maximum_divergence < 1e-13,
        "discrete curl is divergence-free in the empty box"
    );
    for (const auto component : {horizontal, vertical})
        for (std::size_t i = 0;
             i < velocity[component].size();
             ++i)
            check(masked.faces(component).roles[i] !=
                          FaceRole::wall ||
                      velocity[component][i] == 0,
                  "blocked face is impermeable");
    const auto sample =
        free.sample_velocity(initial, {2, 1.125});
    check(sample.x > 0.36 && std::abs(sample.y) < 1e-12,
          "known initial flow at centre");
    const auto wall = free.sample_velocity(initial, {2, 0});
    check(std::hypot(wall.x, wall.y) < 1e-14,
          "stationary wall interpolation");
    std::cout << "MAC face storage, mask boundaries and "
                 "rectangular indexing passed; "
              << "empty-box initial max divergence "
              << maximum_divergence << " /s\n";
}
