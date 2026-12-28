"""Drive and record only the spawned Aviator window on an X11 desktop."""
import ctypes as c
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

app, folder = sys.argv[1], Path(sys.argv[2])
scenario = sys.argv[3:]
surface_views = "--surface-views" in scenario
if surface_views:
    scenario.remove("--surface-views")
views = [("2", "vectors"), ("3", "streamlines"), ("4", "pressure")]
if surface_views:
    views.extend(zip("567890", ("surface-pressure", "surface-shear", "surface-normals",
                                 "pressure-traction", "viscous-traction", "total-force")))
diagnostic_views = "--diagnostic-views" in scenario
if diagnostic_views:
    scenario.remove("--diagnostic-views")
    views.extend((("v", "vorticity"), ("f", "force-history")))
environment = {**os.environ, "SDL_VIDEO_DRIVER": "x11"}
xlib = c.CDLL("libX11.so.6")
Display, Window = c.c_void_p, c.c_ulong
xlib.XOpenDisplay.argtypes = [c.c_char_p]
xlib.XOpenDisplay.restype = Display
xlib.XDefaultRootWindow.argtypes = [Display]
xlib.XDefaultRootWindow.restype = Window
xlib.XStringToKeysym.argtypes = [c.c_char_p]
xlib.XStringToKeysym.restype = c.c_ulong
xlib.XKeysymToKeycode.argtypes = [Display, c.c_ulong]
xlib.XKeysymToKeycode.restype = c.c_ubyte
xlib.XResizeWindow.argtypes = [Display, Window, c.c_uint, c.c_uint]
xlib.XFlush.argtypes = [Display]
xlib.XCloseDisplay.argtypes = [Display]


class Key(c.Structure):
    _fields_ = [("type", c.c_int), ("serial", c.c_ulong), ("send_event", c.c_int),
                ("display", Display), ("window", Window), ("root", Window),
                ("subwindow", Window), ("time", c.c_ulong), ("x", c.c_int),
                ("y", c.c_int), ("root_x", c.c_int), ("root_y", c.c_int),
                ("state", c.c_uint), ("keycode", c.c_uint), ("same_screen", c.c_int)]


class Event(c.Union):
    _fields_ = [("key", Key), ("pad", c.c_long * 24)]


xlib.XSendEvent.argtypes = [Display, Window, c.c_int, c.c_long, c.POINTER(Event)]


def owned_window(pid):
    listing = subprocess.check_output(["xprop", "-root", "_NET_CLIENT_LIST"], text=True)
    for identifier in re.findall(r"0x[0-9a-fA-F]+", listing):
        info = subprocess.run(["xprop", "-id", identifier, "_NET_WM_PID"],
                              capture_output=True, text=True)
        owner = re.search(r"= (\d+)\s*$", info.stdout)
        if owner and int(owner[1]) == pid:
            return int(identifier, 16)
    return None


def key(display, window, name):
    code = xlib.XKeysymToKeycode(display, xlib.XStringToKeysym(name.encode("ascii")))
    assert code
    event = Event()
    event.key.display = display
    event.key.window = window
    event.key.root = xlib.XDefaultRootWindow(display)
    event.key.same_screen = 1
    event.key.keycode = code
    for kind, mask in ((2, 1), (3, 2)):
        event.key.type = kind
        assert xlib.XSendEvent(display, window, 0, mask, c.byref(event))
    xlib.XFlush(display)


def capture(window, destination):
    subprocess.run(["magick", "import", "-silent", "-window", hex(window), str(destination)],
                   check=True, timeout=10)


display = xlib.XOpenDisplay(None)
if not display:
    raise SystemExit("Could not open the X11 display")

log = folder / "desktop-events.jsonl"
snapshot = folder / "desktop-final.json"
recording = None
def history_options(prefix):
    return ([arg for kind in ("force", "probe", "energy")
             for arg in (f"--{kind}-history", folder / f"{prefix}-{kind}.csv")]
            if diagnostic_views else [])


process = subprocess.Popen([app, *scenario, *history_options("desktop"),
                            "--diagnostics", log, "--snapshot", snapshot],
                           env=environment)
try:
    for _ in range(60):
        window = owned_window(process.pid)
        if window:
            break
        assert process.poll() is None, "Aviator exited before opening a window"
        time.sleep(.05)
    else:
        raise RuntimeError("No desktop window found for the Aviator process")
    print(f"Capturing only Aviator window {hex(window)} (PID {process.pid})", flush=True)
    if diagnostic_views:
        key(display, window, "p")
    time.sleep(.35)
    capture(window, folder / "desktop-velocity.png")
    with (folder / "video-capture.log").open("w") as video_log:
        recording = subprocess.Popen([
            "ffmpeg", "-hide_banner", "-loglevel", "warning", "-y",
            "-f", "x11grab", "-window_id", str(window), "-framerate", "12",
            "-draw_mouse", "0", "-i", os.environ["DISPLAY"], "-t", str(len(views) + 1),
            "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", "-c:v", "libx264",
            "-pix_fmt", "yuv420p", "-movflags", "+faststart",
            str(folder / "desktop-demo.mp4")
        ], stdout=video_log, stderr=subprocess.STDOUT)
        for action, view in views:
            time.sleep(.75)
            key(display, window, action)
            time.sleep(.25)
            capture(window, folder / f"desktop-{view}.png")
            if diagnostic_views and view == "vorticity":
                key(display, window, "p")
                time.sleep(.2)
                capture(window, folder / "desktop-probes.png")
        assert recording.wait(timeout=10) == 0, (folder / "video-capture.log")
    key(display, window, "space")
    xlib.XResizeWindow(display, window, 900, 600)
    xlib.XFlush(display)
    time.sleep(.65)
    capture(window, folder / "desktop-resized.png")
    key(display, window, "Escape")
    assert process.wait(timeout=5) == 0
finally:
    if recording is not None and recording.poll() is None:
        recording.terminate()
        recording.wait(timeout=5)
    if process.poll() is None:
        process.terminate()
        process.wait(timeout=5)
    xlib.XCloseDisplay(display)

events = [json.loads(line) for line in log.read_text().splitlines()]
view_frames = [event for event in events if event["event"] == "frame"]
assert events[0]["display"] == "x11"
assert {event["view"] for event in view_frames} == {
    "velocity", *(view for _, view in views)}
resized = [event for event in view_frames if all(abs(value - target) <= 2
               for value, target in zip(event["window"], (900, 600)))]
assert len(resized) >= 5 and len({event["step"] for event in resized[-5:]}) == 1
steps = json.loads(snapshot.read_text())["step"]
reference = folder / "desktop-headless-reference.json"
subprocess.run([app, *scenario, *history_options("headless"), "--headless",
                "--steps", str(steps), "--snapshot", reference],
               check=True)
assert snapshot.read_bytes() == reference.read_bytes()
if diagnostic_views:
    for kind in ("force", "probe", "energy"):
        assert (folder / f"desktop-{kind}.csv").read_bytes() == (folder / f"headless-{kind}.csv").read_bytes()
    print("Accepted force, probe and energy histories match headless byte for byte")
print(f"All modes, paused resize, clean exit and identical headless state after {steps} steps")
