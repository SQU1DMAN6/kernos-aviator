#include "aviator/geometry.hpp"
#include "aviator/framebuffer.hpp"
#include "check.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

using namespace aviator;

int main (
    int argc, char **argv
)
{
    const GridLayout layout({40, 24}, {5, 3});
    const Circle circle({2.25, 1.5}, 0.8);
    const auto occupancy = project(circle, layout);
    const auto solids =
        std::ranges::count(occupancy.cells(), 1);
    check(solids == 124, "cell-centre circle occupancy");
    check(!occupancy.fluid(17, 11) &&
              occupancy.fluid(0, 0) &&
              !occupancy.fluid(-1, 0),
          "solid, fluid and exterior classification");
    check(
        project(Circle({0, 0}, 0.5), layout).fluid(39, 23),
        "projection clips to domain"
    );

    bool rejected = false;
    try
    {
        const Circle invalid({0, 0}, 0);
    }
    catch (const ConfigurationError &)
    {
        rejected = true;
    }
    check(rejected, "invalid circle rejected");
    const Viewport viewport({5, 3}, {40, 24, 640, 392});
    const auto pixel = viewport.to_screen(circle.centre());
    const auto world = viewport.to_world(pixel);
    check(std::abs(world.x - 2.25) < 1e-14 &&
              std::abs(world.y - 1.5) < 1e-14 &&
              viewport.scale() == 128 && pixel.y == 220,
          "uniform projection and y reversal");
    const auto hit =
        trace_segment(occupancy, {0.25, 1.55}, {4.9, 1.55});
    const auto exit =
        trace_segment(occupancy, {0.25, 0.2}, {-1, 0.2});
    check(hit.end == TraceEnd::solid && hit.point.x == 1.5,
          "solid stops backtrace");
    check(exit.end == TraceEnd::outside &&
              exit.point.x == 0,
          "outer wall stops trace");
    check(
        trace_segment(occupancy, {0.25, 0.25}, {0.4, 0.25})
                .end == TraceEnd::complete,
        "unobstructed segment"
    );

    const auto non_finite =
        std::numeric_limits<double>::quiet_NaN();
    check(trace_segment(occupancy,
                        {0.25, 0.25},
                        {non_finite, 0.25})
                  .end == TraceEnd::invalid,
          "invalid sample is reported distinctly");
    const GridLayout corner_grid({2, 2}, {2, 2});
    const Occupancy corner_mask(corner_grid, {0, 1, 0, 0});
    check(trace_segment(corner_mask, {0.5, 0.5}, {1.5, 1.5})
                  .end == TraceEnd::solid,
          "diagonal cannot cross a blocked cell corner");

    if (argc > 1)
    {
        Framebuffer frame({720, 440});
        frame.clear({13, 22, 35});
        for (int j = 0; j < layout.extent().height; ++j)
            for (int i = 0; i < layout.extent().width; ++i)
            {
                const auto p =
                    viewport.to_screen(layout.centre(i, j));
                frame.rectangle({static_cast<int>(p.x) - 8,
                                 static_cast<int>(p.y) - 8,
                                 15,
                                 15},
                                occupancy.fluid(i, j)
                                    ? Colour{33, 55, 74}
                                    : Colour{117, 171, 192},
                                true);
            }
        frame.circle(pixel.x,
                     pixel.y,
                     std::lround(circle.radius() *
                                 viewport.scale()),
                     {255, 226, 156},
                     false);
        frame.save_ppm(argv[1]);
    }
    std::cout << solids
              << " solid cells, coordinate round trips and "
                 "segment stops passed\n";
}
