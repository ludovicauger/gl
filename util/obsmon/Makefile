ARCH    := ecgate
ROOTDIR := $(PWD)

export ARCH ROOTDIR

include $(ROOTDIR)/config/config.$(ARCH)

.DELETE_ON_ERROR:

SQLITE3_FLIB=$(ROOTDIR)/sqlite3/flibs/libfsqlite.a
SQLITE3_FINC=-I$(ROOTDIR)/sqlite3/flibs/
ifeq "$(strip $(BINSQLITE3))" ""
  SQLITE3 ?= sqlite3_install
  CLEAN_SQLITE3=clean_sqlite3
  SQLITE3_LIB=$(ROOTDIR)/sqlite3/sqlite-autoconf-3080002/lib/libsqlite3.a
  SQLITE3_INC=-I$(ROOTDIR)/sqlite3/sqlite-autoconf-3080002/include
else
  SQLITE3=sqlite3_provided
  # Need to provide SQLITE3_LIB and SQLITE3_INC as input
endif

ifeq "$(strip $(MAKEUP))" "yes"
  ODBLIBS_PATH   ?= $(HM_LIB)/src
  ODB_GLUE       ?= $(HM_LIB)/src/odb/scripts/
else
  ODBLIBS_PATH   ?= $(HOMEPACK)/gmkpack_build/
  ODB_GLUE       ?= $(ODBLIBS_PATH)/src/main/odb/scripts/
endif

SQLITE3_CONFIGURE ?= sqlite3_configure

default: obsmon

bindir:
	mkdir -p $(ROOTDIR)/bin

clean_sqlite3:
	cd $(ROOTDIR)/sqlite3/src/sqlite-autoconf-3080002/ && $(MAKE) clean
	-$(RM) -rf $(ROOTDIR)/sqlite3/sqlite-autoconf-3080002
	-$(RM) -f $(ROOTDIR)/sqlite3/src/sqlite-autoconf-3080002/config.log
	-$(RM) -f $(ROOTDIR)/sqlite3/src/sqlite-autoconf-3080002/libtool
	-$(RM) -f $(ROOTDIR)/sqlite3/src/sqlite-autoconf-3080002/sqlite3.pc


clean_fsqlite3:
	cd $(ROOTDIR)/sqlite3/flibs && $(MAKE) clean

clean_obsmon:
	cd $(ROOTDIR)/src && $(MAKE) ARCH=$(ARCH) clean

clean: $(CLEAN_SQLITE3) clean_fsqlite3 clean_obsmon
	-$(RM) -f $(ROOTDIR)/src/dummies.c
	-$(RM) -f $(ROOTDIR)/src/obsmon
	-$(RM) -rf $(ROOTDIR)/bin

sqlite3_configure:
	cd $(ROOTDIR)/sqlite3/src/sqlite-autoconf-3080002/ && aclocal && libtoolize --force && automake --add-missing && autoreconf && automake --add-missing && ./configure --prefix=$(ROOTDIR)/sqlite3/sqlite-autoconf-3080002/ $(SQLITE3_CONF_ARG)

sqlite3_bin: bindir $(SQLITE3_CONFIGURE)
	cd $(ROOTDIR)/sqlite3/src/sqlite-autoconf-3080002/ && $(MAKE) install 

sqlite3_install: sqlite3_bin
	cp $(ROOTDIR)/sqlite3/sqlite-autoconf-3080002/bin/sqlite3 $(ROOTDIR)/bin/.

sqlite3_provided: ./$(ARCH)/bin
	cp $(BINSQLITE3) $(ROOTDIR)/$(ARCH)/bin/.

flibs: $(SQLITE3)
	cd $(ROOTDIR)/sqlite3/flibs && $(MAKE) ARCH=$(ARCH) SQLITE3_INC=$(SQLITE3_INC) FC="$(FC)" CC="$(CC)"

obsmon: bindir flibs
	cd $(ROOTDIR)/src && $(MAKE) ARCH=$(ARCH) ODBLIBS_PATH=$(ODBLIBS_PATH) ODB_GLUE=$(ODB_GLUE) SQLITE3_FINC=$(SQLITE3_FINC) SQLITE3_LIB="$(SQLITE3_LIB)"
	cp $(ROOTDIR)/src/obsmon $(ROOTDIR)/bin


