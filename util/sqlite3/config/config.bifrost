ARCH=krypton


# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := icc -O2 -g -traceback
CCFLAGS := $(MACHINECPP) 

# Fortran
FC := ifort -g -traceback
MYFCFLAGS := -noauto -convert big_endian -assume byterecl -fpic -O2 -fpe0 -fp-model strict -ftz

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -pc 64 -fp-stack-check

# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir
