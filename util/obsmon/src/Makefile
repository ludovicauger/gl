ARCH    := ecgate
ROOTDIR := $(PWD)

export ARCH ROOTDIR

include $(ROOTDIR)/../config/config.$(ARCH)

.DELETE_ON_ERROR:

SQLITE3_FLIB ?=$(ROOTDIR)/../sqlite3/flibs/libfsqlite.a
SQLITE3_FINC ?=-I$(ROOTDIR)/../sqlite3/flibs/
ifeq "$(strip $(BINSQLITE3))" ""
  SQLITE3_LIB ?=$(ROOTDIR)/../sqlite3/sqlite-autoconf-3080002/lib/libsqlite3.a
else
  SQLITE3_LIB ?=
  # Need to provide SQLITE3_LIB as input
endif

ifeq "$(strip $(MAKEUP))" "yes"
  ODBLIBS_PATH   ?= $(HM_LIB)/src
  ODB_GLUE       ?= $(HM_LIB)/src/odb/scripts/
  ODBLIBS       = $(ODBLIBS_PATH)/libECMA.a $(ODBLIBS_PATH)/libCCMA.a  $(ODBLIBS_PATH)/libodbport.a $(ODBLIBS_PATH)/libodb.a $(ODBLIBS_PATH)/libodbdummy.a  $(ODBLIBS_PATH)/libifsaux.a -ldl $(ODBLIBS_EXTRA)
  ODBINC        =-I$(ODBLIBS_PATH)/.modpath
  DUMMIES       = dummies.o
  CREATE_DUMMIES=makeup_dummies
else
  ODBLIBS_PATH   ?= $(HOMEPACK)/gmkpack_build/
  ODB_GLUE       ?= $(ODBLIBS_PATH)/src/main/odb/scripts/
  ODBLIBS       = $(ODBLIBS_PATH)/lib/libcma-odb.main.a $(ODBLIBS_PATH)/lib/libodb.main.a $(ODBLIBS_PATH)/lib/libcma-odb.main.a $(ODBLIBS_PATH)/lib/libifsaux.main.a $(LD_MPI_DUMMY) $(LD_NETCDF_DUMMY) -ldl $(ODBLIBS_EXTRA)
  ODBINC        =-I$(ODBLIBS_PATH)/src/local/odb/module -I$(ODBLIBS_PATH)/src/main/odb/module -I$(ODBLIBS_PATH)/src/local/ifsaux/module -I$(ODBLIBS_PATH)/src/main/ifsaux/module
endif


default: obsmon

clean:
	-$(RM) -f _odb_glue.c
	-$(RM) -f *.o
	-$(RM) -f *.mod

makeup_dummies:
	cp $(ODBLIBS_PATH)/.dummies.c dummies.c
	$(CC) $(CCFLAGS) -c dummies.c 

odb_glue:
	ksh $(ODB_GLUE)/create_odbglue ecma ccma
	$(CC) $(CCFLAGS) -c _odb_glue.c	

DEPS=module_obstypes.o module_odb_extract.o module_obsmon.o find_cma_record.o odb_extract.o read_mandalay_extract.o

obsmon: odb_glue $(CREATE_DUMMIES) $(DEPS) obsmon.o
	$(LD) $(LDFLAGS) $(ODBLIBS) $(SQLITE3_FLIB) $(SQLITE3_LIB) $(DEPS) $(DUMMIES) _odb_glue.o obsmon.o $(SQLITE3_FLIB) $(SQLITE3_LIB) $(ODBLIBS) -o $@

%.o: %.c
	$(CC) $(CCFLAGS) -c $<

%.o: %.F90
	$(FC) $(SQLITE3_FINC) $(ODBINC) $(FCFLAGS) -I. $(FREE) -c $<

%.o: %.f90
	$(FC) $(SQLITE3_FINC) $(ODBINC) $(FCFLAGS) -I. $(FREE) -c $<

%.o: %.F
	$(FC) $(SQLITE3_FINC) $(ODBINC) $(FCFLAGS) -I. $(FIXED) -c $<

%.o: %.f
	$(FC) $(SQLITE3_FINC) $(ODBINC) $(FCFLAGS) -I. $(FIXED) -c $<


