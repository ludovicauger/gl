ARCH=METIE.gnu

CENTREFLAGS = -DMETIE


# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := gcc
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := gfortran44
MYFCFLAGS := -O0 -g -fconvert=big-endian -fbounds-check -Wall -pedantic-errors -pedantic -finit-integer=-666  -finit-real=nan
FREE = -ffree-line-length-none
FIXED = -ffree-line-length-none

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -O2 -g

# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir

# HDF5
HDFINCLUDES := -I/opt/metlib/hdf5/1.8.7/gnu/include
HDFLIBS     := -L/opt/metlib/hdf5/1.8.7/gnu/lib -lhdf5 -lz

#BUFR
BUFR := -L/opt/metlib/bufrlib/000388/gnu/ -lbufrR64 

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(HDFINCLUDES)
CPPFLAGS := -I$(ROOTDIR)/inc $(CENTREFLAGS)

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90

EXTLIBS = $(BUFR) $(HDFLIBS)
