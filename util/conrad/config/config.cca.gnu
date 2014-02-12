ARCH=cca.gnu

CENTREFLAGS = -DUSE_HDF5 -DMETIE


# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := cc
CCFLAGS := -O2 -g $(MACHINECPP)

# Fortran
FC := ftn -emf -g -m64 -fopenmp
FREE=-ffree-form
FIXED=-ffixed-form
MYFCFLAGS :=  -O2 -fbacktrace -fconvert=big-endian -Wall -pedantic-errors -pedantic -finit-integer=-666  -finit-real=nan

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -fbacktrace



# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir

# HDF5
HDFINCLUDES := -I/opt/cray/hdf5/1.8.11/GNU/48/include/
HDFLIBS     := -L/opt/cray/hdf5/1.8.11/GNU/48/lib -lhdf5 -lhdf5_fortran -lz -lsz

#BUFR
BUFR := -L/project/hirlam/harmonie/auxlibs/gnu/38h1.1 -lbufr

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(HDFINCLUDES)
CPPFLAGS := -I$(ROOTDIR)/inc $(CENTREFLAGS)

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90

EXTLIBS = $(BUFR) $(HDFLIBS)
