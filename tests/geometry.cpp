#include "aviator/cut_geometry.hpp"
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
    const CutGeometry geometry(layout, circle);
    const auto solids =
        std::ranges::count(geometry.volume(), 0.);
    check(solids > 0 &&
              geometry.solid_at(circle.centre()) &&
              !geometry.solid_at({.25, .25}),
          "analytic solid and fluid classification");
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
        geometry.trace({0.25, 1.55}, {4.9, 1.55});
    const auto exit =
        geometry.trace({0.25, 0.2}, {-1, 0.2});
    check(hit.end == TraceEnd::solid &&
              std::abs(
                  hit.point.x -
                  (2.25 - std::sqrt(.8 * .8 - .05 * .05))
              ) < 1e-14,
          "solid stops backtrace");
    check(exit.end == TraceEnd::outside &&
              exit.point.x == 0,
          "outer wall stops trace");
    check(geometry.trace({0.25, 0.25}, {0.4, 0.25}).end ==
              TraceEnd::complete,
          "unobstructed segment");

    const auto non_finite =
        std::numeric_limits<double>::quiet_NaN();
    check(geometry.trace({0.25, 0.25}, {non_finite, 0.25})
                  .end == TraceEnd::invalid,
          "invalid sample is reported distinctly");
    const GridLayout aligned({40, 10}, {8, 2});
    const CutGeometry quarter(aligned, Circle({2, 1}, .2));
    const double expected = std::acos(-1.) * .2 * .2 / 4;
    for (int j : {4, 5})
        for (int i : {9, 10})
            check(std::abs(quarter.solid_area(i, j) -
                           expected) < 1e-14,
                  "analytic quarter disk area");
    const auto open = quarter.aperture(0, 2.1, .7, 1.3);
    check(std::abs(open.length -
                   (.6 - 2 * std::sqrt(.2 * .2 -
                                       .1 * .1))) < 1e-14 &&
              std::abs(open.centre - 1) < 1e-14,
          "analytic aperture length and centroid");
    const CutGeometry near(
        aligned, Circle({2 + 1e-10, 1 - 1e-10}, .2)
    );
    double area = 0, dual_area = 0;
    for (int j = 0; j < 10; ++j)
        for (int i = 0; i < 40; ++i)
            area += near.solid_area(i, j);
    for (std::size_t f = 0; f < near.dual(0).volume.size();
         ++f)
        dual_area += near.dual_solid_area(0, f);
    check(
        std::abs(area - 4 * expected) < 2e-14 &&
            std::abs(dual_area - area) < 2e-13,
        "nearly aligned pressure and staggered solid areas"
    );
    bool disconnected = false;
    try
    {
        const CutGeometry invalid(GridLayout({4, 4},
                                             {1, 1}),
                                  Circle({.48, .47}, .22));
    }
    catch (const ConfigurationError &error)
    {
        disconnected =
            std::string_view(error.what())
                .find("Disconnected fluid fragments") !=
            std::string_view::npos;
    }
    check(disconnected,
          "disconnected cut topology rejected");
    std::cout
        << "Quarter-disk area, analytic aperture, near "
           "tangency and disconnected topology verified\n";
    if (argc > 1)
    {
        Framebuffer frame({720, 440});
        frame.clear({13, 22, 35});
        for (int j = 0; j < layout.extent().height; ++j)
            for (int i = 0; i < layout.extent().width; ++i)
            {
                const auto p =
                    viewport.to_screen(layout.centre(i, j));
                frame.rectangle(
                    {static_cast<int>(p.x) - 8,
                     static_cast<int>(p.y) - 8,
                     15,
                     15},
                    geometry.volume()[layout.cell(i, j)] > 0
                        ? Colour{33, 55, 74}
                        : Colour{117, 171, 192},
                    true
                );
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
