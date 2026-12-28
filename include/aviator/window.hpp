#pragma once

#include "aviator/framebuffer.hpp"

struct SDL_Window;

namespace aviator
{
struct WindowEvents
{
    bool quit{};
    bool changed_view{};
    bool toggle_probes{};
    bool toggle_pause{};
    bool resized{};
    View view{};
};

class Window
{
  public:
    explicit Window (Extent extent);
    ~Window ();
    Window (const Window &) = delete;
    Window &operator= (const Window &) = delete;
    WindowEvents poll ();
    void present (const Framebuffer &frame);
    const char *driver () const;
    Extent size () const;
    std::uint32_t id () const;

  private:
    SDL_Window *window_{};
    Rect viewport_{};
    Extent source_{};
    Extent target_{};
    Framebuffer surface_pixels_{{1, 1}};
};
} // namespace aviator
