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
AUTODBL=please-define-auto-double-in-config
AUTODBLSFX=please-define-auto-double-sfx-in-config

BYTESWAPIO=

SHELL=/bin/ksh

#LIBDISK=/dev/shm/$(USER)
#LIBDISK=$(ROOT)

#-- To compile enkf 

CREATE_ENKF=
ENKF_EXES=

#-- Executables 

EXE=$(LIBDISK)/MASTERODB

AUX_EXES ?= $(LIBDISK)/PGD $(LIBDISK)/BLEND $(LIBDISK)/BLENDSUR $(LIBDISK)/OFFLINE $(LIBDISK)/ADDSURF $(LIBDISK)/PREP \
            $(LIBDISK)/ACADFA1D $(LIBDISK)/SODA $(LIBDISK)/FESTAT $(LIBDISK)/CONVERT_ECOCLIMAP_PARAM $(LIBDISK)/ALTO \
            $(LIBDISK)/lfitools $(LIBDISK)/SFXTOOLS $(LIBDISK)/PREGPSSOL $(LIBDISK)/MTEN $(LIBDISK)/ADDPERT $(LIBDISK)/PERTSFC $(LIBDISK)/SPG $(LIBDISK)/LSMIX

ODB_EXES=$(LIBDISK)/ODBTOOLS $(LIBDISK)/BATOR $(LIBDISK)/MANDALAY $(LIBDISK)/PERTCMA $(CREATE_ENKF)

ODB_C_EXES=$(LIBDISK)/ioassign $(LIBDISK)/dcagen

GL_EXES ?= $(LIBDISK)/gl_grib_api $(LIBDISK)/xtool_grib_api $(LIBDISK)/domain_prop_grib_api $(LIBDISK)/fldextr_grib_api \
           $(LIBDISK)/jbconv $(LIBDISK)/cluster $(LIBDISK)/tot_energy $(LIBDISK)/obsextr

OU_EXES=$(LIBDISK)/oulan $(LIBDISK)/ShuffleBufr

MUSC_EXES=$(EXE) $(LIBDISK)/PGD $(LIBDISK)/PREP $(LIBDISK)/gl_grib_api

ALL_EXES=$(BLCOMP) $(ODBSQL) $(EXE) $(AUX_EXES) $(ODB_EXES) $(ODB_C_EXES) $(GL_EXES) $(OU_EXES) $(ENKF_EXES)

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

DALADIN=-DALADIN -DUSE_NETCDF

# util/auxlibs/{rgb, gribex, bufr}

RGB_FCFLAGS=
RGB_CCFLAGS=

GRIBEX_FCFLAGS=
GRIBEX_CCFLAGS=

BUFR_FCFLAGS=
BUFR_CCFLAGS=

#-- (possible) cross compiler & linker for building e.g. odb98.x for the front-end

XLDCC=$(LDCC)

#-- Installation etc.

INSTALL_DIR=$(BASEROOT)/install
BINDIR=$(INSTALL_DIR)/bin
LIBDIR=$(INSTALL_DIR)/lib

#-- GRIB API

GRIB_API_INSTALL=yes
GRIB_API_CONFIG_OPTS += --prefix=$(INSTALL_DIR)

#-- NetCDF

NETCDF_INSTALL=yes
NETCDF_CONFIG_OPTS += --prefix=$(INSTALL_DIR)

# End defaults
