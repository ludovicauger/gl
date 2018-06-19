include $(CONFIGMK)
include $(DEFAULTS)
include $(CONFIG)

All:	$(OBJS)
	@echo "$(OBJS)" | $(XARGS) $(AR) $(AR_UPDATE) $(LIB)

.SUFFIXES:
.SUFFIXES: .f .f90 .F .F90 .F03 .sql .ddl_ .l .y .c .o 

#ODBEXTRAFLAGS=-V -v
ODBEXTRAFLAGS=
ODBSQLFLAGS=-O3 -C -DCANARI -UECMWF $(ODBEXTRAFLAGS)
ODB_COMPILE_DDL=env ODB_COMPILER_FLAGS=odb98.flags $(ODBSQL) $(ODBSQLFLAGS) -c -I . -l $(ODBASE)
#ODB_COMPILE_SQL=$(ODB_COMPILE_DDL) -i -w -s -S # do not use this as the scripts gen_static is used instead
ODB_COMPILE_SQL=$(ODB_COMPILE_DDL) -i -w

%.o : %.ddl_
	$(ODB_COMPILE_DDL) $*.ddl
	$(CMDROOT)/gen_static $(ODBASE) *.sql
	@pwd; ls -ltr $(ODBASE)*.c || :
	@set -e; for f in $(ODBASE)*.c ; do \
	  echo   "$(CC) $(CCFLAGS) -c $$f" ; \
	  $(CC) $(INCL) $(CCFLAGS) -c $$f  ; \
	done

%.o : %.sql
	@/bin/rm -f $*.o
	$(ODB_COMPILE_SQL) $<
	@\mv $(ODBASE)_$*.c $*.c
	@echo   "$(CC) $(CCFLAGS) -c $*.c"
	@$(CC) $(INCL) $(CCFLAGS) -c $*.c

%.o : %.c
	@echo   "$(CC) $(CCFLAGS) -c $<"
	@$(CC) $(INCL) $(CCFLAGS) -c $<

ifeq ($(PROJ),mse)
%.o : %.f90
	@echo           "$(FC) $(FCFLAGS) $(FCFREE) $(AUTODBLSFX) -c $<"
	@set -e; \cd $(<D); bn=$(<F:.f90=); \
	  perl -I$(CMDROOT) $(CMDROOT)/insert_drhook.pl -project=$(PROJ) $(HOOK_PROJS) $$bn.f90; \
	         $(FC) $(INCL) $(FCFLAGS) $(FCFREE) $(AUTODBLSFX) -c .$$bn.F90 && \
		\mv .$$bn.o $$bn.o && /bin/rm -f .$$bn.F90.tmp
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
else 
ifeq ($(PROJ),surfex)
%.o : %.f90
	@echo           "$(FC) $(FCFLAGS) $(FCFREE) $(AUTODBLSFX) -c $<"
	@set -e; \cd $(<D); bn=$(<F:.f90=); \
	  perl -I$(CMDROOT) $(CMDROOT)/insert_drhook.pl -project=$(PROJ) $(HOOK_PROJS) $$bn.f90; \
	         $(FC) $(INCL) $(FCFLAGS) $(FCFREE) $(AUTODBLSFX) -c .$$bn.F90 && \
		\mv .$$bn.o $$bn.o && /bin/rm -f .$$bn.F90.tmp
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
else
%.o : %.f90
	@echo           "$(FC) $(FCFLAGS) $(FCFREE) $(AUTODBL) -c $<"
	@set -e; \cd $(<D); bn=$(<F:.f90=); \
	  perl -I$(CMDROOT) $(CMDROOT)/insert_drhook.pl -project=$(PROJ) $(HOOK_PROJS) $$bn.f90; \
	         $(FC) $(INCL) $(FCFLAGS) $(FCFREE) $(AUTODBL) -c .$$bn.F90 && \
		\mv .$$bn.o $$bn.o && /bin/rm -f .$$bn.F90.tmp
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
endif
endif

ifeq ($(PROJ),utilgl)
%.o : %.f
	@echo           "$(FC) $(FCFLAGS) $(FCFIXED) $(AUTODBL) -c $<"
	@set -e; \cd $(<D); bn=$(<F:.f=); \
	  perl -I$(CMDROOT) $(CMDROOT)/insert_drhook.pl -project=$(PROJ) -suffix=F $(HOOK_PROJS) $$bn.f; \
	         $(FC) $(INCL) $(FCFLAGS) $(FCFIXED) $(AUTODBL) -c .$$bn.F && \
		\mv .$$bn.o $$bn.o && /bin/rm -f .$$bn.F.tmp

	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
endif

ifeq ($(PROJ),mse)
%.o : %.F
	@echo "$(FC) $(FCFLAGS) $(FCFIXED) $(AUTODBLSFX) -c $<"
	@set -e; incl="$(INCL)" ; egrep -i '(use |include )' $< >/dev/null 2>&1 || incl="" ; \
	\cd $(<D); $(FC) $$incl $(FCFLAGS) $(FCFIXED) $(AUTODBLSFX) -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
else 
ifeq ($(PROJ),surfex)
%.o : %.F
	@echo "$(FC) $(FCFLAGS) $(FCFIXED) $(AUTODBLSFX) -c $<"
	@set -e; incl="$(INCL)" ; egrep -i '(use |include )' $< >/dev/null 2>&1 || incl="" ; \
	\cd $(<D); $(FC) $$incl $(FCFLAGS) $(FCFIXED) $(AUTODBLSFX) -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
else
%.o : %.F
	@echo "$(FC) $(FCFLAGS) $(FCFIXED) $(AUTODBL) -c $<"
	@set -e; incl="$(INCL)" ; egrep -i '(use |include )' $< >/dev/null 2>&1 || incl="" ; \
	\cd $(<D); $(FC) $$incl $(FCFLAGS) $(FCFIXED) $(AUTODBL) -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
endif
endif

ifeq ($(filter mpa mse surfex,$(PROJ)),)
%.o : %.F90
	@set -e; \
	ls -n `echo $<` | grep -E "/mpa/"          >/dev/null 2>&1 && adbl="$(AUTODBL)"; \
	ls -n `echo $<` | grep -E "/mse/|/surfex/" >/dev/null 2>&1 && adbl="$(AUTODBLSFX)"; \
	 echo                      "$(FC) $(FCFLAGS) $(FCFREE) $$adbl -c $<"; \
	 \cd $(<D); $(FC) $(INCL) $(FCFLAGS) $(FCFREE) $$adbl -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
else
ifeq ($(filter mpa,$(PROJ)),)
%.o : %.F90
	@set -e; \
	ls -n `echo $<` | grep -E "/mpa/"          >/dev/null 2>&1 && adbl="$(AUTODBL)"; \
	ls -n `echo $<` | grep -E "/mse/|/surfex/" >/dev/null 2>&1 && adbl="$(AUTODBLSFX)"; \
	ls -n `echo $<` | grep -v '/' >/dev/null 2>&1 && adbl="$(AUTODBLSFX)"; \
	echo                      "$(FC) $(FCFLAGS) $(FCFREE) $$adbl -c $<"; \
	\cd $(<D); $(FC) $(INCL) $(FCFLAGS) $(FCFREE) $$adbl -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
else
%.o : %.F90
	@set -e; \
	ls -n `echo $<` | grep -E "/mpa/"          >/dev/null 2>&1 && adbl="$(AUTODBL)"; \
	ls -n `echo $<` | grep -E "/mse/|/surfex/" >/dev/null 2>&1 && adbl="$(AUTODBLSFX)"; \
	ls -n `echo $<` | grep -v '/' >/dev/null 2>&1 && adbl="$(AUTODBL)"; \
	echo                      "$(FC) $(FCFLAGS) $(FCFREE) $$adbl -c $<"; \
	\cd $(<D); $(FC) $(INCL) $(FCFLAGS) $(FCFREE) $$adbl -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
endif
endif

ifeq ($(PROJ),enkf)
%.o : %.F90
	@echo                      "$(FC) $(FCFLAGS) -DALADIN $(FCFREE) -c $<"
	@set -e; \cd $(<D); $(FC) $(INCL) $(FCFLAGS) -DALADIN $(FCFREE) -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
endif

%.o : %.F03
	@echo                      "$(FC) $(FCFLAGS) -DALADIN $(FCFREE) -c $<"
	@set -e; \cd $(<D); $(FC) $(INCL) $(FCFLAGS) -DALADIN $(FCFREE) -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<

ifeq ($(PROJ),uti)
%.o : %.F90
	@echo                      "$(FC) $(FCFLAGS) $(FCFREE) -c $<"
	@set -e; \cd $(<D); $(FC) $(INCL) $(FCFLAGS) $(FCFREE) -c $(<F)
	@$(CMDROOT)/link2modpath $(MOD) $(MODMAP) $(MODPATH) $(ROOT) 0 $<
endif

clean:  tidy
	@/bin/rm -f *.o *.a *.so *.la *.$(MOD) || :
	@/bin/rm -f *.i *.lst *.list || :
ifeq ($(PROJ),utilgl)
	find . -follow -name '.*.F'   -type f | $(XARGS) /bin/rm -f
	find . -follow -name '.*.F90' -type f | $(XARGS) /bin/rm -f
endif
ifeq ($(PROJ),utilmonitor)
	find . -follow -name '.*.F'   -type f | $(XARGS) /bin/rm -f
	find . -follow -name '.*.F90' -type f | $(XARGS) /bin/rm -f
endif
ifeq ($(PROJ),utiloulan)
	find . -follow -name '.*.F'   -type f | $(XARGS) /bin/rm -f
	find . -follow -name '.*.F90' -type f | $(XARGS) /bin/rm -f
endif
ifeq ($(PROJ),mpa)
	find . -follow -name '*.F90'  -type l | $(XARGS) /bin/rm -f
	find . -follow -name '.*.F90' -type f | $(XARGS) /bin/rm -f
endif
ifeq ($(PROJ),mse)
	find . -follow -name '*.F90'  -type l | $(XARGS) /bin/rm -f
	find . -follow -name '.*.F90' -type f | $(XARGS) /bin/rm -f
endif
ifeq ($(PROJ),surfex)
	find . -follow -name '*.F90'  -type l | $(XARGS) /bin/rm -f
	find . -follow -name '.*.F90' -type f | $(XARGS) /bin/rm -f
endif
	@[[ ! -f $(ODBASE).ddl_ ]] || /bin/rm -f *.c *.o *.ddl_ *.lst $(ODBASE).h

tidy:
	@find . -follow -name '*~' -type f | $(XARGS) /bin/rm -f
	@find . -follow -name '#*' -type f | $(XARGS) /bin/rm -f
	@find . -follow -name '*.o'      -size 0 | $(XARGS) /bin/rm -f
	@find . -follow -name "*.$(MOD)" -size 0 | $(XARGS) /bin/rm -f

fdefs:	
	@echo $(FCFLAGS) | sed "s/,/ /g" | awk '{for(i=1;i<=NF;i++){if($$i ~ /-D|U/){printf $$i" "} } {print ""} }'

ifeq ($(PROJ),utilgl)
FCFLAGS += $(DALADIN)
FCFLAGS += $(AUTODBL)
endif

ifeq ($(PROJ),utiloulan)
FCFLAGS += $(AUTODBL)
endif

ifeq ($(PROJ),rgb)
FCFLAGS += $(RGB_FCFLAGS)
CCFLAGS += $(RGB_CCFLAGS)
endif

ifeq ($(PROJ),gribex)
FCFLAGS += $(GRIBEX_FCFLAGS)
CCFLAGS += $(GRIBEX_CCFLAGS)
endif

ifeq ($(PROJ),bufr)
FCFLAGS += $(BUFR_FCFLAGS)
CCFLAGS += $(BUFR_CCFLAGS)
endif

# These main programs do not have KIND declarations
driver_off_omp.o:   FCFLAGS += $(AUTODBLSFX)
ncpost.o:           FCFLAGS += $(AUTODBLSFX)
pgd.o:              FCFLAGS += $(AUTODBLSFX)
prep.o:             FCFLAGS += $(AUTODBLSFX)
offline.o:          FCFLAGS += $(AUTODBLSFX)
soda.o:             FCFLAGS += $(AUTODBLSFX)
soda_makeup.o:      FCFLAGS += $(AUTODBLSFX)
convert_ecoclimap_param.o:          FCFLAGS += $(AUTODBLSFX)
spg.o:              FCFLAGS += $(AUTODBLSFX)
