##########################################################
#                                                        #
# Compiler Options                                       #
#                                                        #
##########################################################
#
# use splr.pl script for dependency generation
# 

DO_ASM = NO
USE_SPLR = YES
USE_SPLR_WRAP = NO
AVOID_CPP = NO

OPT_BASE   =  -convert big_endian -r8 -g -assume nosource_include -assume byterecl -fpic -traceback -fp-model precise 
OPT_PERF0  =  -O0 
OPT_PERF2  =  -O2 -fpe0 -ftz
OPT_CHECK  =  -fp-stack-check -ftrapuv -fpe3 -fp-speculation=strict -check all
OPT_I8     =  -i8
#
# Integer 4/8 option
#
MNH_INT   ?=I4
ifeq "$(MNH_INT)" "I8"
OPT_BASE         += $(OPT_I8)
MNH_MPI_RANK_KIND ?=8
else
MNH_MPI_RANK_KIND ?=4
endif

OPT       = $(OPT_BASE) $(OPT_PERF2)
OPT0      = $(OPT_BASE) $(OPT_PERF0)
OPT_NOCB  = $(OPT_BASE) $(OPT_PERF2)

ifeq "$(OPTLEVEL)" "DEBUG"
OPT       = $(OPT_BASE) $(OPT_PERF0) $(OPT_CHECK)
OPT0      = $(OPT_BASE) $(OPT_PERF0) $(OPT_CHECK)
OPT_NOCB  = $(OPT_BASE) $(OPT_PERF0)
CFLAGS   += -g
endif

FCFLAGS_OMP= -qopenmp -qopenmp-threadprivate=compat
ifeq "$(VER_MPI)" "NOMPI"
F90= ifort
CC = icc
else
F90= mpiifort
CC = mpiicc
endif
#
REALFC=ifort

CFLAGS_OMP=
ifeq "$(VER_OMP)" "NOOMP"
FCFLAGS_OMP=
CFLAGS_OMP=
endif

F90FLAGS  = $(FCFLAGS_OMP) $(OPT)
F77  = $(F90)
F77FLAGS  = $(FCFLAGS_OMP) $(OPT)
FX90 = $(F90)
FX90FLAGS = $(FCFLAGS_OMP) $(OPT)
LDFLAGS    =  $(FCFLAGS_OMP) -ldl -lrt
CFLAGS = $(CFLAGS_OMP) -DLINUX -DLITTLE_ENDIAN -DLITTLE -O0 -DPOINTER_64

# preprocessing flags
CPP = cpp -P -traditional -Wcomment
FPPFLAGS_SURFEX    =

TARGET_GRIBEX=linux
CNAME_GRIBEX=ifort

# Include Makefile.SURFEX.mk
include Makefile.SURFEX.mk

##########################################################
#                                                        #
# extra VPATH, Compilation flag modification             #
#         systeme module , etc ...                       #
#         external precompiled module librairie          #
#         etc ...                                        #
#                                                        #
##########################################################
OPT_PERF1  =  -O1
OBJS_O1= spll_schu.o spll_ps2str.o spll_p_abs.o spll_ini_one_way_n.o spll_urban_solar_abs.o
$(OBJS_O1) : OPT = $(OPT_BASE) $(OPT_PERF1)


