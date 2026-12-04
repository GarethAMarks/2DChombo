# -*- Mode: Makefile -*-
# Rotating boson star evolution with the twist-compatible cartoon method.
# Set CHOMBO_HOME to your Chombo/lib (e.g. export CHOMBO_HOME=...).

DIM = 2

GRCHOMBO_SOURCE = ../../Source

ebase = Main_RotatingBS2D

LibNames = AMRTimeDependent AMRTools BoxTools

src_dirs := $(GRCHOMBO_SOURCE)/utils \
            $(GRCHOMBO_SOURCE)/simd  \
            $(GRCHOMBO_SOURCE)/CCZ4  \
            $(GRCHOMBO_SOURCE)/Matter  \
            $(GRCHOMBO_SOURCE)/CartoonTwist  \
            $(GRCHOMBO_SOURCE)/BoxUtils  \
            $(GRCHOMBO_SOURCE)/GRChomboCore  \
            $(GRCHOMBO_SOURCE)/TaggingCriteria  \
            $(GRCHOMBO_SOURCE)/AMRInterpolator \
            $(GRCHOMBO_SOURCE)/BlackHoles

# Apparent horizon finder (needs PETSc): make all AHFINDER=TRUE
# (PETSC_DIR defaults to the Debian/Ubuntu petsc-dev location)
ifeq ($(AHFINDER),TRUE)
  PETSC_DIR ?= /usr/lib/petsc
  src_dirs += $(GRCHOMBO_SOURCE)/ApparentHorizonFinder
  cxxcppflags := ${cxxcppflags} -DUSE_AHFINDER -I$(PETSC_DIR)/include
  XTRALIBFLAGS += -L$(PETSC_DIR)/lib -Wl,-rpath,$(PETSC_DIR)/lib \
                  $(shell pkg-config --libs-only-l $(PETSC_DIR)/lib/pkgconfig/petsc.pc 2>/dev/null || echo -lpetsc)
endif

# Massless real scalar field (e.g. a ring from the solver's rsf_ring), adds
# the variables rsf, rsf_Pi: make all RSF=TRUE (run make realclean when
# switching, the objects do not track the flag)
ifeq ($(RSF),TRUE)
  cxxcppflags := ${cxxcppflags} -DCARTOONTWIST_RSF
endif

include $(CHOMBO_HOME)/mk/Make.test
