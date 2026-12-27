#include "aviator/font.hpp"
#include "aviator/framebuffer.hpp"
#include "check.hpp"

#ifdef AVIATOR_WINDOW
#include "aviator/window.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#endif

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <limits>

using namespace aviator;

int main (
    int argc, char **argv
)
{
    constexpr Colour black{0, 0, 0};
    constexpr Colour red{220, 25, 64};
    constexpr Colour green{64, 235, 125};
    Framebuffer frame({9, 7}, 48);
    check(frame.stride() == 48 &&
              frame.allocation_size() == 336,
          "padded stride");
    frame.clear(green);
    check(frame.pixels()[8] == green &&
              frame.pixels()[9] == black &&
              frame.pixels()[12] == green,
          "clear leaves padding intact");
    frame.clear(black);
    frame.plot(-1, 0, red);
    frame.plot(9, 0, red);
    frame.plot(0, 7, red);
    check(frame.row(0)[0] == black && frame.row(7).empty(),
          "plot and row clipping");
    frame.rectangle({-2, -1, 5, 4}, red, true);
    check(frame.row(2)[2] == red &&
              frame.row(2)[3] == black,
          "clipped fill");
    frame.rectangle({1, 1, 5, 5}, green, false);
    check(frame.row(5)[5] == green &&
              frame.row(3)[3] == black,
          "rectangle outline");
    frame.clear(black);
    frame.circle(4, 3, 3, green, false);
    check(frame.row(0)[4] == green &&
              frame.row(3)[7] == green &&
              frame.row(3)[4] == black,
          "circle outline");
    frame.clear(black);
    frame.circle(0, 0, 2, red, true);
    check(frame.row(1)[1] == red &&
              frame.row(2)[2] == black,
          "clipped circle fill");
    const auto maximum = std::numeric_limits<int>::max();
    frame.circle(0, 0, maximum, red, true);
    check(frame.row(6)[8] == red,
          "oversized filled circle");
    frame.clear(black);
    frame.line(
        std::numeric_limits<int>::min(), 2, maximum, 2, red
    );
    frame.vertical(-4, 10, 8, green);
    frame.horizontal(9, 3, 5, red);
    frame.line(-3, -3, 9, 9, green);
    check(frame.row(2)[7] == red &&
              frame.row(6)[8] == green &&
              frame.row(5)[3] == red &&
              frame.row(3)[3] == green,
          "lines and clipping");
    frame.resize({160, 90});
    check(frame.stride() == 640 && frame.row(0)[0] == black,
          "resize resets storage");

    for (const auto font : {BitmapFont::kernos_8x16,
                            BitmapFont::kernos_16x32})
    {
        const auto [width, height] = glyph_size(font);
        Framebuffer glyph({width * 2, height * 2},
                          width * 8 + 16);
        glyph.clear(green);
        const TextStyle transparent{font, red, {}};
        draw_text(glyph, 0, 0, "A\n?", transparent);
        const auto reference =
            std::vector<Colour>(glyph.pixels().begin(),
                                glyph.pixels().end());
        check(std::ranges::count(reference, red) > 0 &&
                  std::ranges::count(reference, green) > 0,
              "font foreground and transparency");
        glyph.clear(green);
        draw_text(glyph, 0, 0, "A\n\001", transparent);
        check(std::ranges::equal(glyph.pixels(), reference),
              "newline and unsupported character fallback");
        glyph.resize({width, height});
        draw_text(glyph,
                  -2,
                  -2,
                  "A long clipped line",
                  {font, red, green, 1, 1});
        check(std::ranges::count(glyph.pixels(), green) > 0,
              "opaque glyph and clipping after resize");
        draw_text(glyph,
                  width - 1,
                  height - 1,
                  "A",
                  {font, red, green});
        check(glyph.row(height - 1).size() ==
                  static_cast<std::size_t>(width),
              "bottom and right glyph clipping");
    }

    if (argc > 1)
    {
        Framebuffer sample({640, 360});
        sample.clear({19, 31, 45});
        sample.rectangle({30, 30, 580, 300},
                         {80, 120, 152},
                         false);
        sample.rectangle({-24, 75, 210, 65}, green, true);
        sample.circle(320, 180, 112, {62, 124, 197}, true);
        sample.circle(
            320, 180, 116, {224, 239, 252}, false
        );
        sample.line(-100, 275, 740, 83, red);
        sample.save_ppm(argv[1]);
    }
#ifdef AVIATOR_WINDOW
    Window window({160, 90});
    frame.clear(red);
    window.present(frame);
    auto *native = SDL_GetWindowFromID(window.id());
    check(native != nullptr, "native window");
    check(SDL_SetWindowSize(native, 361, 205),
          "request window resize");
    for (int wait = 0;
         wait < 100 &&
         std::abs(window.size().width - 361) > 2;
         ++wait)
    {
        window.poll();
        SDL_Delay(10);
    }
    std::cout << "Window size after resize: "
              << window.size().width << 'x'
              << window.size().height << '\n';
    SDL_Event event{};
    event.type = SDL_EVENT_KEY_DOWN;
    event.key.key = SDLK_4;
    check(SDL_PushEvent(&event), "queued key event");
    const auto events = window.poll();
    check(events.changed_view &&
              events.view == View::pressure,
          "view switching");
    window.present(frame);
    auto *surface = SDL_GetWindowSurface(native);
    check(surface &&
              std::abs(window.size().width - 361) <= 2 &&
              std::abs(window.size().height - 205) <= 2,
          "present after resize");
    Colour pixel{};
    check(SDL_ReadSurfacePixel(surface,
                               surface->w / 2,
                               surface->h / 2,
                               &pixel.r,
                               &pixel.g,
                               &pixel.b,
                               nullptr) &&
              pixel == red,
          "presented RGB matches framebuffer");
    check(SDL_ReadSurfacePixel(surface,
                               0,
                               0,
                               &pixel.r,
                               &pixel.g,
                               &pixel.b,
                               nullptr) &&
              pixel == black,
          "presentation letterboxing");
    const int centre_x = surface->w / 2;
    const int centre_y = surface->h / 2;
    Framebuffer thin_stroke({surface->w * 2,
                             surface->h * 2});
    thin_stroke.clear(black);
    thin_stroke.vertical(0,
                         thin_stroke.extent().height - 1,
                         2 * centre_x + 1,
                         red);
    window.present(thin_stroke);
    surface = SDL_GetWindowSurface(native);
    check(SDL_ReadSurfacePixel(surface,
                               centre_x,
                               centre_y,
                               &pixel.r,
                               &pixel.g,
                               &pixel.b,
                               nullptr) &&
              pixel.r == red.r / 2 && pixel.b == red.b / 2,
          "downscaling preserves coverage of a thin label "
          "stroke");

    event.type = SDL_EVENT_WINDOW_CLOSE_REQUESTED;
    event.window.windowID = window.id();
    check(SDL_PushEvent(&event) && window.poll().quit,
          "window close event");
    std::cout << "Window presented and resized via "
              << window.driver() << '\n';
#endif
    std::cout << "Framebuffer, RGBA layout, clipping and "
                 "primitives passed\n";
}
