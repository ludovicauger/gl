#
# The worker Makefile invoked by master $(ROOT)/Makefile
# It only works from the working directory $(ROOT)
#
# Author: Sami Saarinen, ECMWF,  11-Feb-2000
#

AR_SUFFIX	=a
AR_CREATE	=ar -cr
AR_UPDATE	=ar -r
AR_CONTENTS	=ar -tv
AR_EXTRACT	=ar -xv

EXTMODULES	=no
EXTMODULES_DIR	=/cc/rd/module/compiler_name/$(CYCLE)
INSTALL_DIR	=no
JOBLIB_DIR	=no
EXES		=foobar
BULK		=compiler lib aux y2k cma2odb preodb tools
LIBS		=libodbmain libodb libodbport libodbdummy $(DBASES) 

LIBDEST		=$(ROOT)

include $(ROOT)/build/config.$(ARCH)

all:		$(LIBS) exes
	@[[ "$(INSTALL_DIR)" = no ]] || ( \
	  tarfile=$(INSTALL_DIR)/Exes_Install.tar; \
	  cd $(ROOT)/compiler; tar -cf $$tarfile *.x || : ; \
	  cd $(ROOT)/tools   ; tar -uf $$tarfile *.x || : ; \
	  (tar -tvf $$tarfile && ls -ltr $$tarfile) || : ; \
	  tarfile=$(INSTALL_DIR)/Includes_Install.tar; \
	  cd $(ROOT)/include ; tar -cf $$tarfile odb.h; \
	  cd $(ROOT)/module  ; [[ ! -f odb.mod ]] || tar -uf $$tarfile odb*.mod; \
	  cd $(ROOT)/module  ; [[ ! -f ODB.mod ]] || tar -uf $$tarfile ODB*.mod; \
	  (tar -tvf $$tarfile && ls -ltr $$tarfile) || : ; \
	  tarfile=$(INSTALL_DIR)/Libs_Install.tar; \
	  cd $(LIBDEST) ; tar -cf $$tarfile lib*.$(AR_SUFFIX); \
	  (tar -tvf $$tarfile && ls -ltr $$tarfile) || : ; \
	  ls  -ltr $(INSTALL_DIR)/*Install.tar; \
	)

exes:		$(EXES)

foobar:

joblib:		$(LIBS)
	[[ "$(INSTALL_DIR)" = no || "$(JOBLIB_DIR)" = no ]] || ( \
	  echo "Creating 'libodb.$(AR_SUFFIX)' for ARCH=$(ARCH), IFS-cycle=$(CYCLE)"; \
	  echo "Output will go into $(JOBLIB_DIR) directory"; \
	  tarfile=$(JOBLIB_DIR)/Includes.tar; \
	  echo "Creating temporary tarfile $$tarfile"; \
	  cd $(ROOT)/include ; tar -cf $$tarfile odb.h tsmbnice.h hugenice.h; \
	  cd $(ROOT)/ddl     ; tar -uf $$tarfile *.inc; \
	  for DB in $(DBASES) ; do \
	    cd $(ROOT)/ddl.$$DB ; tar -uf $$tarfile $${DB}.ddl_ $${DB}_H.h $${DB}_Sstatic.c ; \
	  done ; \
	  cd $(ROOT)/module  ; [[ ! -f odb.mod ]] || \
		tar -uf $$tarfile odb*.mod parnice*.mod context.mod stackdb.mod str.mod iodist.mod ; \
	  cd $(ROOT)/module  ; [[ ! -f ODB.mod ]] || \
		tar -uf $$tarfile ODB*.mod PARNICE*.mod CONTEXT.mod STACKDB.mod STR.mod IODIST.mod ; \
	  (tar -tvf $$tarfile && ls -ltr $$tarfile) || : ; \
	)
	[[ "$(INSTALL_DIR)" = no || "$(JOBLIB_DIR)" = no ]] || ( \
	  tarfile=$(JOBLIB_DIR)/Libs.tar; \
	  echo "Creating temporary tarfile $$tarfile"; \
	  cd $(LIBDEST) ; tar -cf $$tarfile lib*.$(AR_SUFFIX); \
	  (tar -tvf $$tarfile && ls -ltr $$tarfile) || : ; \
	  cd $(JOBLIB_DIR); pwd; ls -ltr *.tar; \
	  echo "Creating final 'libodb.$(AR_SUFFIX)' for ..."; \
	  mkdir include lib || : ; \
	  (cd include ; rm -f * ; tar xvf ../Includes.tar ; chmod u+w * ; pwd ; ls -ltr) ; \
	  (cd lib     ; rm -f * ; tar xvf ../Libs.tar) ; \
	  rm -f *.tar; \
	)
	[[ "$(INSTALL_DIR)" = no || "$(JOBLIB_DIR)" = no ]] || ( \
	  cd $(JOBLIB_DIR)/lib; \
	  static=`$(AR_CONTENTS) libodbdummy.$(AR_SUFFIX) | grep _static_init | awk '{print $$NF}'` ; \
	  echo "static='$$static'" ; \
	  echo "  Extracting objects from libodbdummy.$(AR_SUFFIX) ..."; \
	  echo "$(AR_EXTRACT) libodbdummy.$(AR_SUFFIX) $$static" ; \
	        $(AR_EXTRACT) libodbdummy.$(AR_SUFFIX) $$static  ; \
	)
	[[ "$(INSTALL_DIR)" = no || "$(JOBLIB_DIR)" = no ]] || ( \
	  cd $(JOBLIB_DIR)/lib; \
	  for DB in $(DBASES) ; do \
	    echo "  Extracting objects from lib$${DB}.$(AR_SUFFIX) ..."; \
	    rm -f $${DB}_static_init.o ; \
	    $(AR_EXTRACT) lib$${DB}.$(AR_SUFFIX) ; \
	  done; \
	  echo "  Extracting objects from (original/kernel) libodb.$(AR_SUFFIX) ..."; \
	  $(AR_EXTRACT) libodb.$(AR_SUFFIX) ; \
	  echo "  Extracting objects from libodbport.$(AR_SUFFIX) ..."; \
	  $(AR_EXTRACT) libodbport.$(AR_SUFFIX) ; \
	  echo "  Extracting objects from libodbmain.$(AR_SUFFIX) ..."; \
	  $(AR_EXTRACT) libodbmain.$(AR_SUFFIX) Odbtools.o viewer.o ; \
	  rm -f lib*.$(AR_SUFFIX) ; \
	  echo "  Now re-creating libodb.$(AR_SUFFIX) ..."; \
	  $(AR_CREATE) libodb.$(AR_SUFFIX) *.o ; \
	  rm -f *.o; \
	  $(AR_CONTENTS) libodb.$(AR_SUFFIX) ; \
	  chmod u+w libodb.$(AR_SUFFIX) ; pwd ; ls -ltr ; \
	)

$(EXES):	marsbar

$(BULK):	marsbar
	(cd $@; pwd; \
	  $(MAKE) \
		ARCH=$(ARCH) CYCLE=$(CYCLE) ROOT=$(ROOT) \
		all)

module:		marsbar
	(cd $@; pwd; \
	  $(MAKE) \
		ARCH=$(ARCH) CYCLE=$(CYCLE) ROOT=$(ROOT) \
		EXTMODULES_DIR=$(EXTMODULES_DIR) \
		$(EXTMODULES))

marsbar:

lib aux y2k cma2odb tools preodb:	module

# Applicable databases (built with ODB/SQL-compiler)

$(DBASES):	compiler marsbar
	(cd ddl.$@; pwd; \
	  $(MAKE) ARCH=$(ARCH) CYCLE=$(CYCLE) ROOT=$(ROOT) INSTALL_DIR=$(INSTALL_DIR) DBASE=$@ all)
	-rm -f $(LIBDEST)/lib$@.$(AR_SUFFIX)
	(cd ddl.$@ ; $(AR_CREATE) $(LIBDEST)/lib$@.$(AR_SUFFIX) $@.o $@_Sstatic.o)
	(cd ddl.$@ ; $(AR_UPDATE) $(LIBDEST)/lib$@.$(AR_SUFFIX) $@_T_*.o)
	(cd ddl.$@ ; $(AR_UPDATE) $(LIBDEST)/lib$@.$(AR_SUFFIX) $@_[a-z]*.o)
	@$(AR_CONTENTS) $(LIBDEST)/lib$@.$(AR_SUFFIX)
	@ls -ltr $(LIBDEST)/lib$@.$(AR_SUFFIX)

# ODB-related main-programs only

libodbmain:	$(LIBDEST)/libodbmain.$(AR_SUFFIX)

$(LIBDEST)/libodbmain.$(AR_SUFFIX):	module cma2odb preodb tools marsbar
	-rm -f $(ROOT)/tools/*.x
	-rm -f $@
	(cd cma2odb ; $(AR_CREATE) $@ [A-Z]*.o)
	(cd preodb  ; $(AR_UPDATE) $@ [A-Z]*.o)
	(cd tools   ; $(AR_UPDATE) $@ *.o)
	@$(AR_CONTENTS) $@
	@ls -ltr $@

# ODB-kernel routines (independent of outside world)

libodb:	$(LIBDEST)/libodb.$(AR_SUFFIX)

$(LIBDEST)/libodb.$(AR_SUFFIX):	module lib aux y2k marsbar
	-rm -f $(ROOT)/tools/*.x
	-rm -f $@
	(cd module  ; $(AR_CREATE) $@ odb*.o)
	(cd module  ; $(AR_UPDATE) $@ parnice*.o context.o stackdb.o str.o iodist.o)
	(cd lib     ; $(AR_UPDATE) $@ [a-z]*.o)
	(cd aux     ; $(AR_UPDATE) $@ [a-z]*.o)
	(cd y2k     ; $(AR_UPDATE) $@ [a-z]*.o)
	@$(AR_CONTENTS) $@
	@ls -ltr $@

# ODB <=> IFS/ARPEGE port

libodbport:	$(LIBDEST)/libodbport.$(AR_SUFFIX)

$(LIBDEST)/libodbport.$(AR_SUFFIX):	module cma2odb preodb marsbar
	-rm -f $(ROOT)/tools/*.x
	-rm -f $@
	(cd cma2odb ; $(AR_CREATE) $@ [a-z]*.o)
	(cd preodb  ; $(AR_UPDATE) $@ [a-z]*.o)
	@$(AR_CONTENTS) $@
	@ls -ltr $@

# Some dummies

libodbdummy:		$(LIBDEST)/libodbdummy.$(AR_SUFFIX)

$(LIBDEST)/libodbdummy.$(AR_SUFFIX):	lib tools marsbar
	-rm -f $(ROOT)/tools/*.x
	-rm -f $@
	(cd lib   ; $(AR_CREATE) $@ [A-Z]*.o)
	(cd module; $(AR_UPDATE) $@ *.o)
	@$(AR_CONTENTS) $@
	@ls -ltr $@

clean:
	-rm -f $(LIBDEST)/*
	-rm -f */TMP_*
	-rm -f */core
	-rm -f core
	-rm -f *.o
	-rm -f */*Install.tar
	-[[ "$(INSTALL_DIR)" = no ]] || rm -f $(INSTALL_DIR)/*Install.tar
	-for DB in $(DBASES) ; do \
	  (cd ddl.$$DB; pwd; \
	   $(MAKE) ARCH=$(ARCH) CYCLE=$(CYCLE) ROOT=$(ROOT) DBASE=$$DB clean); \
	done
	-for DIR in module $(BULK) ; do \
	  (cd $$DIR; pwd; \
	   $(MAKE) ARCH=$(ARCH) CYCLE=$(CYCLE) ROOT=$(ROOT) clean); \
	done
	
