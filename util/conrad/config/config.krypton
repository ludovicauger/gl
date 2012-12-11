ARCH=gimle

CENTREFLAGS = -DUSE_HDF5


# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := gcc 
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := ifort
MYFCFLAGS := -O2 -traceback -g -DLITTLE_ENDIAN

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -O2 -traceback -g

# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir

# HDF5
HDFINCLUDES := -I$(HDF5_DIR)/include
HDFLIBS     := -L$(HDF5_DIR)/lib -lhdf5_fortran -lhdf5 -lz

#BUFR
BUFR := -L$(BUILD_DIR)/src -lbufr 

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -module $(ROOTDIR)/$(ARCH)/mod $(HDFINCLUDES)
CPPFLAGS := -I$(ROOTDIR)/inc $(CENTREFLAGS) 

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90

EXTLIBS = $(BUFR) $(HDFLIBS)
