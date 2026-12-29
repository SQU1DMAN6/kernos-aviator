.DEFAULT_GOAL := all
.DELETE_ON_ERROR:

CONFIG ?= release
ifeq ($(origin CC),default)
CC := clang
endif
CC ?= clang
PYTHON ?= python3
PKG_CONFIG ?= pkg-config
ifeq ($(origin CXX),default)
CXX := clang++
endif
CXX ?= clang++

ifeq ($(CONFIG),release)
mode_flags := -O3 -DNDEBUG
else ifeq ($(CONFIG),debug)
mode_flags := -O0 -g
else ifeq ($(CONFIG),sanitisers)
sanitiser_flags := -fsanitize=address,undefined
mode_flags := -O0 -g $(sanitiser_flags) -fno-omit-frame-pointer
else ifeq ($(CONFIG),headless)
mode_flags := -O3 -DNDEBUG
else
$(error Unknown CONFIG '$(CONFIG)'. Choose release, debug, sanitisers or headless)
endif

build_dir := build/$(CONFIG)
app := $(build_dir)/kernos-aviator
core_objects := $(addprefix $(build_dir)/src/,configuration.o geometry.o)
fluid_objects := $(core_objects) $(addprefix $(build_dir)/src/,grid.o solver.o pressure_multigrid.o cut_geometry.o cut_flux.o cut_momentum.o surface.o flow_field.o probes.o energy.o wall.o)
font_objects := $(addprefix $(build_dir)/src/,font.o fonts/kernos8x16.o fonts/kernos16x32.o)
graphics_objects := $(build_dir)/src/framebuffer.o $(build_dir)/src/configuration.o
visualisation_objects := $(fluid_objects) $(build_dir)/src/framebuffer.o $(build_dir)/src/visualisation.o $(font_objects)
app_objects := $(addprefix $(build_dir)/src/,main.o output.o measurements.o) $(visualisation_objects)

ifneq ($(CONFIG),headless)
window := ON
window_objects := $(build_dir)/src/window.o
app_objects += $(window_objects)
sdl_cflags = $(shell $(PKG_CONFIG) --cflags sdl3)
sdl_libs = $(shell $(PKG_CONFIG) --libs sdl3)

$(build_dir)/src/main.o $(build_dir)/src/window.o $(build_dir)/tests/graphics.o: private window_cppflags = -DAVIATOR_WINDOW $(sdl_cflags)
$(build_dir)/src/main.o $(build_dir)/src/window.o $(build_dir)/tests/graphics.o: | check-sdl
$(app) $(build_dir)/test_graphics: private window_libs = $(sdl_libs)
else
window := OFF
endif

.PHONY: all test benchmarks clean check-compiler check-sdl
all: $(app)

$(app): $(app_objects)
$(build_dir)/test_graphics: $(build_dir)/tests/graphics.o $(graphics_objects) $(font_objects) $(window_objects)
$(build_dir)/test_geometry: $(build_dir)/tests/geometry.o $(graphics_objects) $(build_dir)/src/geometry.o $(build_dir)/src/cut_geometry.o
$(build_dir)/test_flow_diagnostics: $(build_dir)/tests/flow_diagnostics.o $(fluid_objects)
$(build_dir)/test_transport: $(build_dir)/tests/transport.o $(fluid_objects)
$(build_dir)/test_cut: $(build_dir)/tests/cut.o $(fluid_objects)
$(build_dir)/test_grid: $(build_dir)/tests/grid.o $(fluid_objects)
$(build_dir)/numerical_probe: $(build_dir)/tests/numerical_probe.o $(fluid_objects)
$(build_dir)/framebuffer_benchmark: $(build_dir)/tests/framebuffer_benchmark.o $(graphics_objects)

test_programs := $(addprefix $(build_dir)/,test_graphics test_geometry test_grid numerical_probe test_cut test_flow_diagnostics test_transport)
$(app) $(test_programs) $(build_dir)/framebuffer_benchmark:
	$(CXX) $(LDFLAGS) $(sanitiser_flags) -pthread $^ $(window_libs) $(LDLIBS) -o $@

$(build_dir)/%.o: %.cpp Makefile | check-compiler
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) -Iinclude $(window_cppflags) $(CXXFLAGS) -std=c++20 -Wall -Wextra -Wpedantic -Wshadow $(mode_flags) -pthread -MMD -MP -c $< -o $@

$(build_dir)/%.o: %.c Makefile | check-c-compiler
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=c17 -Wall -Wextra -Wpedantic $(mode_flags) -MMD -MP -c $< -o $@

.PHONY: check-c-compiler
check-c-compiler:
	@$(CC) --version | sed -n '1p' | grep -q 'clang version ' || { \
	    printf '%s\n' 'Kernos Aviator requires Clang. Set CC=clang.' >&2; exit 1; \
	}

check-compiler:
	@version="$$($(CXX) --version)" || exit 1; \
	first_line=$$(printf '%s\n' "$$version" | sed -n '1p'); \
	case "$$first_line" in \
	    *"clang version "*) printf '%s\n' "$$first_line" ;; \
	    *) printf '%s\n' 'Kernos Aviator requires Clang. Set CXX=clang++.' >&2; exit 1 ;; \
	esac

check-sdl:
	@$(PKG_CONFIG) --atleast-version=3.2.0 sdl3 || { \
	    printf '%s\n' 'The window build requires SDL3 development files (3.2.0 or later) and pkg-config.' >&2; \
	    exit 1; \
	}

test: $(app) $(test_programs)
	$(PYTHON) tests/configuration.py $(app)
	$(PYTHON) tests/fonts.py
	SDL_VIDEO_DRIVER=dummy $(build_dir)/test_graphics
	$(build_dir)/test_geometry
	$(build_dir)/test_grid
	$(build_dir)/test_cut
	$(build_dir)/test_transport
	$(build_dir)/test_flow_diagnostics
	$(PYTHON) tests/numerical.py $(build_dir)/numerical_probe $(app)
	$(PYTHON) tests/boundaries.py $(app) $(build_dir)/numerical_probe
	$(PYTHON) tests/cut_channel.py $(app) $(window)
	$(PYTHON) tests/diagnostic_io.py $(app) $(window)
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) tests/wake_analysis.py
	$(PYTHON) tests/integration.py $(app) $(window)

benchmarks: $(app) $(build_dir)/framebuffer_benchmark

clean:
	rm -rf -- build

-include $(wildcard $(build_dir)/src/*.d $(build_dir)/src/fonts/*.d $(build_dir)/tests/*.d)
