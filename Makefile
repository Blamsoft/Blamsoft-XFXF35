RACK_DIR = ../..
SLUG = Blamsoft-XFXFilter
VERSION = 0.6.0

# FLAGS will be passed to both the C and C++ compiler
ifdef ARCH_LIN
FLAGS += -include force_link_glibc_2.23.h
endif
CFLAGS +=
CXXFLAGS +=

# Careful about linking to libraries, since you can't assume much about the user's environment and library search path.
# Static libraries are fine.
LDFLAGS +=

# Add .cpp and .c files to the build
SOURCES += $(wildcard src/*.cpp)

# Add files to the ZIP package when running `make dist`
DISTRIBUTABLES += $(wildcard LICENSE*) res $(TARGET)

# Include the VCV plugin Makefile framework
include ../../plugin.mk

FLAGS += -fno-strict-aliasing
