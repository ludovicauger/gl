ARCH=bi

# CPP
MACHINECPP :=
CPP        := cpp

# C
CC      := icc
CCFLAGS := -O2 -g  $(MACHINECPP) 

# Fortran
FC := ifort
FCFLAGS := -O0 -traceback -g

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
ODBLIBS_EXTRA := -Nmpi -lmpi -Nmkl -lmkl_lapack95_lp64 -openmp -openmp-threadprivate compat -L$(NETCDF_DIR)/lib -lnetcdf
LD          := $(FC)
LDFLAGS     := -O2 -traceback -g 

# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir

