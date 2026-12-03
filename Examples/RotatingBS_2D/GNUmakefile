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

include $(CHOMBO_HOME)/mk/Make.test
