# Defaults

NPES=8
OPTS=

FOPT=

COPT=

DEFS=

CC=c_compiler
CCFLAGS=$(COPT) $(DEFS)

FC=fortran_compiler
FCFLAGS=$(FOPT) $(DEFS)

FCFREE=free-format
FCFIXED=fixed-format
AUTODBL=auto-double

BYTESWAPIO=

SHELL=/bin/ksh

#LIBDISK=/dev/shm/$(USER)
#LIBDISK=$(ROOT)

#-- Executables 

EXE=$(LIBDISK)/MASTERODB

AUX_EXES ?= $(LIBDISK)/PGD $(LIBDISK)/BLEND $(LIBDISK)/BLENDSUR $(LIBDISK)/OFFLINE $(LIBDISK)/ADDSURF $(LIBDISK)/PREP $(LIBDISK)/ACADFA1D $(LIBDISK)/SODA $(LIBDISK)/STAT $(LIBDISK)/DIACOV $(LIBDISK)/CONVERT_ECOCLIMAP_PARAM $(LIBDISK)/ALTO $(LIBDISK)/lfitools

ODB_EXES=$(LIBDISK)/ODBTOOLS $(LIBDISK)/BATOR $(LIBDISK)/MANDALAY

ODB_C_EXES=$(LIBDISK)/ioassign

GL_EXES ?= $(LIBDISK)/domain_prop $(LIBDISK)/fldextr $(LIBDISK)/gl $(LIBDISK)/obsextr $(LIBDISK)/xtool $(LIBDISK)/create_forcing

MON_EXES=$(LIBDISK)/verobs $(LIBDISK)/odbstat $(LIBDISK)/rejstat $(LIBDISK)/satbimon $(LIBDISK)/jbconv

OU_EXES=$(LIBDISK)/oulan $(LIBDISK)/ShuffleBufr

MUSC_EXES=$(EXE) $(LIBDISK)/PGD $(LIBDISK)/PREP $(LIBDISK)/gl

ALL_EXES=$(BLCOMP) $(ODBSQL) $(EXE) $(AUX_EXES) $(ODB_EXES) $(ODB_C_EXES) $(GL_EXES) $(MON_EXES) $(OU_EXES)

#-- Linker

LDCC=$(CC) $(COPT)

LD=$(FC)
LDSERIAL=$(LD)
LDFLAGS=
SYSLIBS=

AR=ar
AR_UPDATE=ruv
AR_EXTRACT=xv

RANLIB=ranlib

PRESEARCH=
POSTSEARCH=

MPIDIR=

#LEX=flex -l -v
LEX=$(CMDROOT)/flexfix -l -v
YACC=yacc -d

YACCLEX_LIBS=-ll -ly -lm

BLCOMP=$(LIBDISK)/bl95.x
ODBSQL=$(LIBDISK)/odb98.x

UNDEFS=$(LIBDISK)/undefs
UNDEF_GREPSTR=undefined reference to
KEEP_THESE=

LOADMAP=$(LIBDISK)/load.map

#ODBS=PREODB CCMA ECMA ECMASCR
ODBGLUE=_odb_glue

# util/gl

DALADIN=-DALADIN -DPREC32 -DUSE_NETCDF

# util/auxlibs/{rgb, gribex, bufr}

RGB_FCFLAGS=
RGB_CCFLAGS=

GRIBEX_FCFLAGS=
GRIBEX_CCFLAGS=

BUFR_FCFLAGS=
BUFR_CCFLAGS=

#-- (possible) cross compiler & linker for building e.g. odb98.x for the front-end

XLDCC=$(LDCC)

# End defaults
