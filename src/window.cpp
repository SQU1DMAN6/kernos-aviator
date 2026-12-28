#include "aviator/window.hpp"

#include <SDL3/SDL.h>

#include <algorithm>
#include <cmath>
#include <string_view>

namespace aviator
{
namespace
{
std::runtime_error window_error (
    const char *operation
)
{
    return std::runtime_error(std::string(operation) +
                              ": " + SDL_GetError());
}
} // namespace

Window::Window (
    Extent extent
)
{
    if (!SDL_InitSubSystem(SDL_INIT_VIDEO))
        throw window_error("Initialising SDL video");
    // Wayland uses SDL's texture upload to present the
    // CPU-drawn surface.
    const bool wayland =
        std::string_view(SDL_GetCurrentVideoDriver()) ==
        "wayland";
    SDL_SetHint(SDL_HINT_FRAMEBUFFER_ACCELERATION,
                wayland ? "1" : "0");
    const std::string title =
        "Kernos Aviator " + std::string(version);
    window_ =
        SDL_CreateWindow(title.c_str(),
                         extent.width,
                         extent.height,
                         SDL_WINDOW_RESIZABLE |
                             SDL_WINDOW_HIGH_PIXEL_DENSITY);
    if (window_ == nullptr)
    {
        const auto error =
            window_error("Opening the window");
        SDL_QuitSubSystem(SDL_INIT_VIDEO);
        throw error;
    }
    SDL_SetWindowMinimumSize(window_, 160, 90);
}

Window::~Window ()
{
    SDL_DestroyWindow(window_);
    SDL_QuitSubSystem(SDL_INIT_VIDEO);
}

WindowEvents Window::poll ()
{
    WindowEvents result;
    SDL_Event event;
    while (SDL_PollEvent(&event))
    {
        if (event.type == SDL_EVENT_QUIT ||
            event.type == SDL_EVENT_WINDOW_CLOSE_REQUESTED)
            result.quit = true;
        if (event.type == SDL_EVENT_WINDOW_RESIZED ||
            event.type ==
                SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED)
            result.resized = true;
        if (event.type != SDL_EVENT_KEY_DOWN ||
            event.key.repeat)
            continue;

        const auto key = event.key.key;
        if (key == SDLK_ESCAPE)
            result.quit = true;
        else if (key == SDLK_SPACE)
            result.toggle_pause = !result.toggle_pause;
        else if (key == SDLK_P)
            result.toggle_probes = !result.toggle_probes;
        else if (key == SDLK_F)
        {
            result.changed_view = true;
            result.view = View::force_history;
        }
        else if (key == SDLK_V)
        {
            result.changed_view = true;
            result.view = View::vorticity;
        }
        else if ((key >= SDLK_1 && key <= SDLK_9) ||
                 key == SDLK_0)
        {
            result.changed_view = true;
            result.view =
                key == SDLK_0
                    ? View::total_force
                    : static_cast<View>(key - SDLK_1);
        }
    }
    return result;
}

void Window::present (
    const Framebuffer &frame
)
{
    auto *target = SDL_GetWindowSurface(window_);
    if (!target)
        throw window_error("Getting the window surface");
    const auto extent = frame.extent();
    if (target->w <= 0 || target->h <= 0)
        return;

    const Colour *origin = frame.pixels().data();
    int pitch = static_cast<int>(frame.stride());
    if (target->w != extent.width ||
        target->h != extent.height)
    {
        if (target_.width != target->w ||
            target_.height != target->h ||
            source_.width != extent.width ||
            source_.height != extent.height)
        {
            target_ = {target->w, target->h};
            source_ = extent;
            const double scale =
                std::min(static_cast<double>(target->w) /
                             extent.width,
                         static_cast<double>(target->h) /
                             extent.height);
            const int width = std::clamp<int>(
                std::lround(scale * extent.width),
                1,
                target->w
            );
            const int height = std::clamp<int>(
                std::lround(scale * extent.height),
                1,
                target->h
            );
            viewport_ = {(target->w - width) / 2,
                         (target->h - height) / 2,
                         width,
                         height};
            surface_pixels_.resize(target_);
        }
        const auto [x, y, width, height] = viewport_;
        if (width < extent.width || height < extent.height)
        {
            // Sample from both sides of the destination
            // pixel centre so narrow text strokes are still
            // visible when the window shrinks.
            const auto coordinate =
                [] (int index, int input, int output)
            {
                return std::clamp(
                    (index + 0.5) * input / output - 0.5,
                    0.0,
                    input - 1.0
                );
            };
            for (int row = 0; row < height; ++row)
            {
                const double sy =
                    coordinate(row, extent.height, height);
                const int top = static_cast<int>(sy);
                const auto upper = frame.row(top);
                const auto lower =
                    frame.row(std::min(top + 1,
                                       extent.height - 1));
                auto output =
                    surface_pixels_.row(y + row).subspan(
                        x, width
                    );
                for (int col = 0; col < width; ++col)
                {
                    const double sx = coordinate(
                        col, extent.width, width
                    );
                    const int left = static_cast<int>(sx);
                    const int right =
                        std::min(left + 1,
                                 extent.width - 1);
                    const auto blend =
                        [&] (std::uint8_t Colour::*channel)
                    {
                        const double above =
                            std::lerp(upper[left].*channel,
                                      upper[right].*channel,
                                      sx - left);
                        const double below =
                            std::lerp(lower[left].*channel,
                                      lower[right].*channel,
                                      sx - left);
                        return static_cast<std::uint8_t>(
                            std::lerp(above,
                                      below,
                                      sy - top) +
                            0.5
                        );
                    };
                    output[col] = {blend(&Colour::r),
                                   blend(&Colour::g),
                                   blend(&Colour::b),
                                   blend(&Colour::a)};
                }
            }
        }
        else
            for (int row = 0; row < height; ++row)
            {
                const auto input =
                    frame.row(std::int64_t{row} *
                              extent.height / height);
                auto output =
                    surface_pixels_.row(y + row).subspan(
                        x, width
                    );
                for (int col = 0; col < width; ++col)
                    output[col] =
                        input[std::int64_t{col} *
                              extent.width / width];
            }
        origin = surface_pixels_.pixels().data();
        pitch = static_cast<int>(surface_pixels_.stride());
    }
    if (!SDL_LockSurface(target))
        throw window_error("Locking the window surface");
    const bool converted =
        SDL_ConvertPixels(target->w,
                          target->h,
                          SDL_PIXELFORMAT_RGBA32,
                          origin,
                          pitch,
                          target->format,
                          target->pixels,
                          target->pitch);
    SDL_UnlockSurface(target);
    if (!converted)
        throw window_error("Converting framebuffer pixels");
    if (!SDL_UpdateWindowSurface(window_))
        throw window_error("Presenting the framebuffer");
}

const char *Window::driver () const
{
    return SDL_GetCurrentVideoDriver();
}

Extent Window::size () const
{
    Extent extent;
    if (!SDL_GetWindowSize(window_,
                           &extent.width,
                           &extent.height))
        throw window_error("Getting the window size");
    return extent;
}
std::uint32_t Window::id () const
{
    return SDL_GetWindowID(window_);
}
} // namespace aviator
