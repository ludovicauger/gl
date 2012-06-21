#
# Makefile to build database specific objects (from CREATE TABLEs and VIEWs)
#

include $(ROOT)/build/config.$(ARCH)

ENV	=env 	ODB_CC="$(ODB_CC)" \
		ODB_IOASSIGN_PARAMS="$(ODB_IOASSIGN_PARAMS)" \
		ODB_IOASSIGN_MAXPROC=$(ODB_IOASSIGN_MAXPROC) \
		ODB_SETUP_FILE=$(DBASE).setup \
		ODB_SETUP_SHELL=$(SHELL) \
		ODB_COMPILER_FLAGS=$(ODB_COMPILER_FLAGS)

COMPILE	=$(ENV) $(ODBSQL) -c -I $(INCL) $(ODBSQLFLAGS) -l $(DBASE)
COMPILE_TABLES=$(COMPILE)
COMPILE_VIEWS=$(COMPILE) -i -s -w -S

include $(ROOT)/ddl.$(DBASE)/$(DBASE).dep

INSTALL_DIR=no
INSTALL_FILE=$(INSTALL_DIR)/$(DBASE)_Install.tar

all:	$(DBASE)

$(DBASE):	tables views
	chmod u+x $(DBASE).setup
	-@rm -f IOASSIGN.$(DBASE)
	@[[ $(DBASE) != PREODB ]] || ( \
		mv $(DBASE).setup $(DBASE).setup_tmp && \
		cat $(DBASE).setup_tmp | \
		sed "s|\(d/[a-z]*\) P|\1 -c '#gzip -1' P|" > $(DBASE).setup && \
		chmod u+x $(DBASE).setup; \
		rm -f $(DBASE).setup_tmp )
	[[ -x ioassign ]] || ln -s $(ROOT)/tools/ioassign . 2>/dev/null
	env IOASSIGN=IOASSIGN.$(DBASE) $(DBASE).setup
	cat IOASSIGN.$(DBASE)
	@[[ "$(INSTALL_DIR)" = no ]] || \
	  tar -cf $(INSTALL_FILE) $(TABLE_TARGET) IOASSIGN.$(DBASE)
	@[[ "$(ASO)" != so ]] || ( \
	  [[ $(DBASE).so -nt $(DBASE).o ]] || \
	    $(LDSHARED) $(DBASE).o $(DBASE)_T_*.o $(LIBSHARED) -o $(DBASE).so; \
	  for V in $(VIEWS) ; do \
	    [[ $(DBASE)_$$V.so -nt $(DBASE)_$$V.o ]] || \
	      $(LDSHARED) $(DBASE)_$$V.o $(DBASE).so -o $(DBASE)_$$V.so; \
	  done ; ls -ltr $(DBASE)*.so; \
	  [[ "$(INSTALL_DIR)" = no ]] || tar -uf $(INSTALL_FILE) $(DBASE)*.so )
	@[[ "$(INSTALL_DIR)" = no ]] || ( \
	  tar -tvf $(INSTALL_FILE); ls  -ltr $(INSTALL_FILE))

#-- Dependencies (for both TABLES and VIEWS)

TABLE_DEPEND=$(DDLS) $(INCL)/odb.h $(ODB_COMPILER_FLAGS)

TABLE_TARGET=$(DBASE).o $(DBASE).ddl_ $(DBASE)_H.h

$(TABLE_TARGET):	$(TABLE_DEPEND)	$(ODBSQL)
	-rm -f $(TABLE_TARGET)
	-rm -f $(DBASE)*.c
	-rm -f $(DBASE)*.o
	$(COMPILE_TABLES) $(DBASE).ddl || (rm -f $(TABLE_TARGET) ; exit 1)

views:		$(TABLE_TARGET)
	@for V in $(VIEWS) ; do \
	  [[ $(DBASE)_$$V.o -nt $$V.sql ]] || ( \
		echo $(COMPILE_VIEWS) $$V.sql ; \
		     $(COMPILE_VIEWS) $$V.sql ) ; \
	done
	@[[ $(DBASE)_Sstatic.o -nt $(DBASE)_Sstatic.c ]] || ( \
		echo $(ODB_CC) -c $(DBASE)_Sstatic.c ; \
		     $(ODB_CC) -c $(DBASE)_Sstatic.c )

tables:		$(TABLE_TARGET)
	@for T in $(TABLES) ; do \
	  [[ -f $(DBASE)_T_$$T.o ]] || (rm -f $(TABLE_TARGET) ; exit 1) \
	done

#--

clean:
	-rm -f *.lst
	-rm -f $(DBASE).ddl_
	-rm -f $(DBASE)*.o
	-rm -f $(DBASE)*.so
	-rm -f $(DBASE).setup
	-rm -f IOASSIGN.$(DBASE)
	-rm -f $(DBASE)_H.h
	-rm -f $(DBASE)*.c
	-rm -f $(DBASE)_Sstatic.c.old
	-rm -f ioassign
