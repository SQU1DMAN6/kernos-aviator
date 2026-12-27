#include "aviator/framebuffer.hpp"

#include <chrono>
#include <iostream>
#include <string_view>

int main ()
{
    using Clock = std::chrono::steady_clock;
    using namespace aviator;
    Framebuffer frame({1280, 720});
    const auto measure = [&] (std::string_view name,
                              int samples,
                              const auto &operation)
    {
        for (int i = 0; i < 10; ++i)
            operation(i);
        const auto start = Clock::now();
        for (int i = 0; i < samples; ++i)
            operation(i);
        const double ms =
            std::chrono::duration<double, std::milli>(
                Clock::now() - start
            )
                .count();
        std::cout << name << ',' << samples << ','
                  << ms / samples << '\n';
    };
    std::cout << "operation,samples,mean_ms\n";
    measure("clear_1280x720",
            200,
            [&] (int i)
            {
                frame.clear(
                    {static_cast<std::uint8_t>(i), 63, 195}
                );
            });
    measure("filled_rectangle_800x450",
            200,
            [&] (int i)
            {
                frame.rectangle({i, 110, 800, 450},
                                {94, 183, 172},
                                true);
            });
    measure("filled_circle_radius_260",
            200,
            [&] (int i)
            {
                frame.circle(
                    440 + i, 350, 260, {168, 85, 184}, true
                );
            });
    measure("diagonal_line_1280x720",
            5000,
            [&] (int i)
            {
                frame.line(
                    -5, i % 37, 1280, 700, {245, 225, 190}
                );
            });
}
