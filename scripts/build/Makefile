#
# *** E-Make ( E stands for Easy (?) )
#
#     - search for dependencies
#     - default for FORTRAN and C files
#     - allow for native or cross compilation
#     - allow for fixed or free format
#     - driven by arch-specific includes
#     - compilation of all files in current dir (ALLSRC) or of a subset of files (SRC)
#     - forward dependencies: clearcase related (touched), what is modified or what includes modified files
#                             => what SRC needs recompilation in current dir
#     - recursive dependencies: what needs recompilation because file is an include/module
#     - this Makefile creates forward dependencies but relies on pre-generated .../bin structure for each project
#       for the recursive dependencies
#
# *** no-(c) 1999 Eric.Sevault@meteo.fr
#
#     - 01/04/1999 : release 0.1
#     - 20/05/2001 : modified by Nils.Wedi@ecmwf.int
#     - 10/01/2002 : version 1.0 Nils Wedi
#     - 10/04/2002 : version 2.0 Nils Wedi
#     - 22/08/2002 : added ODB compilation by Sami.Saarinen@ecmwf.int


# --------------------------------------------------------------------
# --- Define Make behavior
# --------------------------------------------------------------------

VERSION = 1.0

MYSUFFIXES := .s .y .l .ddl .sql .ddl_ .c .F .F90 .mod .M .o .ok .F03 .cc

.SUFFIXES:
.SUFFIXES: $(MYSUFFIXES)

# --------------------------------------------------------------------
# --- required environment variables
# --------------------------------------------------------------------

ifndef XMAKE
  XMAKE := /ccvobs/scripts/build
endif

ifndef BUILDARCH
  BUILDARCH := undefined
endif

ifndef NATIVE
  NATIVE := false
endif

ifndef SCRATCH
  SCRATCH := /ws/scratch/rd/rdx
endif

ifndef EXPVER
  EXPVER := compile
endif

ifndef TMP
  TMP := $(SCRATCH)/$(EXPVER)
endif

ifndef TMPMOD
  TMPMOD := $(TMP)/$(BUILDARCH)
endif

ifndef LIBS
  LIBS := $(TMP)/lib
endif

ifndef XLIB
  XLIB := $(LIBS)
endif

ifndef BINS
  BINS := $(TMP)/bin
endif

ifndef CCRD
  CCRD := /ccvobs
endif

ifndef CCSHARE
  CCSHARE := /ccvobs
endif

ifndef DROOT
  DROOT := /vol/rdx_dir/dependencies
endif

ifndef MKDEPEND
  MKDEPEND := false
endif

ifndef MKDEPENDBINPATHROOT
  MKDEPENDBINPATHROOT := $(TMP)/$(PROJECT)/bin
endif

ifndef MKDEPENDBINPATH
  MKDEPENDBINPATH := $(MKDEPENDBINPATHROOT)/$(TASK)
endif

ifndef DO_FORWARD_DEPEND
  DO_FORWARD_DEPEND := true
endif

ifndef FOR_SCM
  FOR_SCM := 0
endif

ifndef ALLSRCFILE
  ALLSRCFILE := $(TMP)/allsrc.info
endif

# --------------------------------------------------------------------
# --- Configuration defaults
# --------------------------------------------------------------------

TASK     := $(PROJECT)
TASKLIST := $(PROJECT)
SUBTASK  := $(TASK)

PWD      := $(shell pwd)
CURRENT_DIR := $(shell basename $(PWD))
COMPILE_TIME :=$(shell date| tr ' ' '_')

DIFF	:= cmp -s

AR        := ar
ARFLAGSU  := -rv
ARFLAGSC  := -qv
ARFLAGSX  := -xv

TAR        := tar
TARFLAGSU  := -uvhf
TARFLAGSC  := -cvhf

FC       := f90
FC03     := f03
CC       := cc
CXX      := g++
LD       = $(FC)
LDCC     = $(CC)

# Autopromote real*4 -> real*8 by default, unless 
# #include "tsmbkind.h" -line found or explicitly set to no
AUTOPROMOTE := yes

FFLAGS   := 
F90FLAGS = $(FFLAGS)
F03FLAGS = $(FFLAGS)

CCFLAGS  := -O 
CMODINC  := -I
CXXFLAGS :=

F90AUTO  :=
F90FIXED :=
F90FREE  :=

F03AUTO  :=
F03FIXED :=
F03FREE  :=

FF90SUFFIX := 
FF03SUFFIX := 
FFSUFFIX   := 

FMODINC  := -I
FMODEXT  := mod
FMODUP   := no

CPP      := /lib/cpp
#CPP      := cc -E
CPPDEFPROJ := 
CCPPDEFPROJ := 
CPPFLAGS := -D$(BUILDARCH)
CPPCLAGS := -D$(BUILDARCH)

LEX      := lex -v
YACC     := yacc -d
YACCLEX  := no
YACCLEX_LIBS := -ll -ly -lm

ODB_FILTER := no
ODBSQL 	    := $(shell \whence odb98.x || echo "/bin/echo")
# ECMWF
ODBSQLCPPFLAGS := -UCANARI -DECMWF
#ODBSQLCPPFLAGS := -UCANARI
# and in MeteoFrance (probably) :
#ODBSQLCPPFLAGS := -DCANARI -UECMWF
ODBSQLFLAGS := -V -O3 -C $(ODBSQLCPPFLAGS)
ODBASE      := $(TASK)
ODB_COMPILE_DDL := $(ODBSQL) $(ODBSQLFLAGS) -c -I . -l $(ODBASE)
# -S -s removed, since *_Sstatic.c is created only once
#ODB_COMPILE_SQL := $(ODB_COMPILE_DDL) -i -w -S -s 
ODB_COMPILE_SQL := $(ODB_COMPILE_DDL) -i -w

CC_COMPILE = $(CC) $(CCFLAGS) $(INCDEPC) $(CPPCLAGS) $(CCPPDEFPROJ)

AUTOVPATH := false

# Note, that each project requiring to build absolutes need to define this and note that = not := is important!
# eg. BUILD_ABS = $(shell $(LD) -o $(BINS)/$(basename $(notdir $(file))) -L$(LIBS) -l$(TASK) -lec -lemos -lnag)

# --------------------------------------------------------------------
# --- Overwrite defaults, combined setup variables
# --------------------------------------------------------------------

# root source of make setup environment
ifndef MKROOT
  MKROOT   := $(XMAKE)
endif

# general architecture specific defaults
ifndef MKARCH
  MKARCH   := $(MKROOT)/arch/Makefile.in.$(BUILDARCH)
endif

include $(MKARCH)

# local setup locations and files
ifndef MKLOC
  MKLOC    := loc
endif

# experiment specific defaults for architecture
ifndef MKSETUP
  MKSETUP  := $(TMP)/Makefile.setup.$(BUILDARCH).$(TASK)
endif

-include $(MKSETUP)

# project specific defaults
ifndef MKTOPLOC
  MKTOPLOC := $(MKROOT)/Makefile.root.$(TASK)
endif

ifdef PROJECT
  include $(MKTOPLOC)
endif

-include Makefile.$(MKLOC)
-include Makefile.$(MKLOC).$(BUILDARCH)
-include Makefile.$(MKLOC).src.$(TASK)

#absolutes to be build
-include Makefile.$(MKLOC).abs

# user additions + overrides
ifndef MKUSER
  MKUSER  := $(TMP)/Makefile.setup.$(EXPVER)
endif

-include $(MKUSER)

# local generic variables

ifndef LIB
  LIB := $(TMP)/$(BUILDARCH)/lib$(TASK).tar
endif

ifndef LIBA
  LIBA := $(TMP)/$(BUILDARCH)/lib$(TASK).a
endif

MKTARU := $(TAR) $(TARFLAGSU) $(LIB)
MKTARC := $(TAR) $(TARFLAGSC) $(LIB)

MKLIBU := $(AR) $(ARFLAGSU) $(LIBA)
MKLIBC := $(AR) $(ARFLAGSC) $(LIBA)

ifndef ALLPROJECTS
  ALLPROJECTS := $(shell cd $(CCRD) ; ls */Makefile 2>/dev/null | cut -f1 -d"/" )
endif

# --------------------------------------------------------------------
# --- Set subdirs
# --------------------------------------------------------------------

ifndef SUBDIRS
  SUBDIRS  := $(shell \ls -p | grep -v Makefile 2>/dev/null | sed -n -e 's/bin\///p' -e 's/\///p' -e 's/\@//p' )
endif

# --------------------------------------------------------------------
# --- Set VPATH, search path for modules and includes, 
# --- AUTOVPATH for non-clearcase builds
# --------------------------------------------------------------------

ifeq ($(AUTOVPATH),true)
  ifndef AUTOROOT
    AUTOROOT:=.
  endif
#ifndef AUTOSEARCH
#AUTOSEARCH:= include mod
#endif
#VPATH += $(foreach key, $(AUTOSEARCH), $(shell \cd $(AUTOROOT); find $$PWD -type d -name "*$(key)*" -print))
  VPATH := $(shell \cd $(AUTOROOT); find $$PWD -type d -print )
endif

ifndef VPATH
  VPATH := $(foreach dir, $(SUBDIRS), $(PWD)/$(dir))
endif

# pre-compiled modules, cycle + project are added from makefile.root
# . path is included because of re-make of .h includes
ifeq ($(FOR_SCM),1)
  CCPATHSCM := $(CCRD)/scmec
  SCMVPATH  := $(CCPATHSCM)/module $(CCPATHSCM)/dummy $(CCPATHSCM)/include
  VPATH := . $(SCMVPATH) $(VPATH) $(ADDVPATH) $(PRECOMVPATH)
else
  VPATH := . $(VPATH) $(ADDVPATH) $(PRECOMVPATH)
endif

# --------------------------------------------------------------------
# --- Create sources and objects lists
# --------------------------------------------------------------------

# subset of files to be compiled, usually included from Makefile.$(MKLOC).src.$(TASK) 
ifndef SRC
  SRC :=
endif

# all src-files in current directory
ifndef ALLSRC
  ALLSRC := $(wildcard $(foreach suf, $(filter-out .o .ok .mod .M .root .dep .loc, $(MYSUFFIXES)), *$(suf)))
endif

SRC := $(filter-out $(CCEXCLUDE_FILES), $(SRC))
ALLSRC := $(filter-out $(CCEXCLUDE_FILES), $(ALLSRC))

ifeq ($(ODB_FILTER),yes)
  SRC    := $(shell $(MKROOT)/odb_filter.ksh "$(ODBASE)" s "$(ODBSQLCPPFLAGS)" $(SRC))
  ALLSRC := $(shell $(MKROOT)/odb_filter.ksh "$(ODBASE)" s "$(ODBSQLCPPFLAGS)" $(ALLSRC))
endif

ifndef DOTH
  DOTH := $(wildcard *.h)
endif

ifndef DOTMAKE
  DOTMAKE := $(wildcard *.$(MKLOC).src.$(TASK) *.dep.* *.$(MKLOC).abs)
endif

ifndef OBJS
  OBJS := $(addsuffix .o, $(basename $(SRC)))
endif

ifndef ALLOBJS
  ALLOBJS := $(addsuffix .o, $(basename $(ALLSRC)))
endif

ifeq ($(ODB_FILTER),yes)
  OBJS    := $(shell $(MKROOT)/odb_filter.ksh "$(ODBASE)" o "$(ODBSQLCPPFLAGS)" $(OBJS))
  ALLOBJS := $(shell $(MKROOT)/odb_filter.ksh "$(ODBASE)" o "$(ODBSQLCPPFLAGS)" $(ALLOBJS))
endif

ifndef HOBJS
  HOBJS := $(addsuffix .ok, $(basename $(DOTH)))
endif

# --------------------------------------------------------------------
# --- Set VPATH and include directories
# --------------------------------------------------------------------

ifndef INCVPATH
  INCVPATH := $(wildcard Makefile_$(FMODEXT)_$(FMODUP).dep.* $(foreach dir, $(VPATH), $(dir)/Makefile_$(FMODEXT)_$(FMODUP).dep.*) )
endif

ifndef INCDEPF
  INCDEPF := $(foreach dir, $(VPATH), $(FMODINC)$(dir))
endif

ifndef INCDEPC
  INCDEPC := $(foreach dir, $(VPATH), $(CMODINC)$(dir))
endif

ifndef INCBOTH
  INCBOTH := $(INCDEPF)  
  ifneq "$(FMODINC)" "$(CMODINC)"
    INCBOTH := $(INCDEPC) $(INCBOTH)  
  endif
endif

ifndef PROJECT_TASKLIST
  PROJECT_TASKLIST := $(foreach task, $(TASKLIST), $(PROJECT):$(task))
endif

# --------------------------------------------------------------------
# --- Prevent suspicious exports to any (perl/ksh) sub-processes
# --------------------------------------------------------------------

unexport PWD ALLSRC SRC DOTH OBJS HOBJS ALLOBJS
unexport SUBDIRS
unexport AUTOVPATH AUTOROOT AUTOSEARCH

MAKEOPTS := $(foreach flag, $(MAKEFLAGS), -$(flag))

MAKEOPTS := -S $(MAKEOPTS)

# --------------------------------------------------------------------
# --- export variables for (perl/ksh) sub-processes
# --------------------------------------------------------------------

export FMODEXT FMODUP MKROOT CCEXCLUDE PATH EXPVER SCRATCH BUILDARCH NATIVE
export CCINCLUDE ODBASE YACCLEX CPP TASK
export CCSHARE CCRD MKDEPENDBINPATH

# --------------------------------------------------------------------
# --- Define command macros, general function definitions
# --------------------------------------------------------------------

#  adds dir/file into a tar file including any local compilation additions for later compilation
define prep-comp
 if [ $(MKDEPEND) = "true" ] ; then \
  ( $(SHELL) $(MKROOT)/make_depend.ksh -c $< -o $@ -T $(TASK) -P $(PROJECT) -p $(MKDEPENDBINPATH) -r $(CCRD) -R $(CCSHARE) -v "$(VPATH)" $? ) ;\
 else \
  ( $(SHELL) $(MKROOT)/prep_comp.ksh -r $(CCRD) -R $(INCLROOT)/$(CYCLE)/$(PROJECT) -l "$(LIB)" -c $< -o $@ ) ;\
 fi
endef

define prep-comp-all
  ( $(SHELL) $(MKROOT)/prep_comp.ksh -r $(CCRD) -R $(CCSHARE) -l "$(LIB)" $? )
endef

# decide on free or fixed format
# apply individual file filters here if required (ie. call a filter perl script and add with &&)
define f-compile
  if   [ $(AUTOPROMOTE) = "yes" ] ; then \
    x=$(shell perl -w $(MKROOT)/perl/fkind.pl $< || exit 1) ;\
    if   [ $$x = "no"    ] ; then $(f-comp-fixed)      ;\
    elif [ $$x = "auto"  ] ; then $(f-comp-fixedauto)  ;\
    fi ;\
  else \
    $(f-comp-fixed)  ;\
  fi
endef

# apply individual file filters here if required (ie. call a filter perl script and add with &&)
define f90-compile
  if   [ $(AUTOPROMOTE) = "yes" ] ; then \
    x=$(shell perl -w $(MKROOT)/perl/fkind.pl $< || exit 1) ;\
    if   [ $$x = "no"    ] ; then $(f90-comp-free)      ;\
    elif [ $$x = "auto"  ] ; then $(f90-comp-freeauto)  ;\
    fi ;\
  else \
    $(f90-comp-free)  ;\
  fi
endef

define f03-compile
  if   [ $(AUTOPROMOTE) = "yes" ] ; then \
    x=$(shell perl -w $(MKROOT)/perl/fkind.pl $< || exit 1) ;\
    if   [ $$x = "no"    ] ; then $(f03-comp-free)      ;\
    elif [ $$x = "auto"  ] ; then $(f03-comp-freeauto)  ;\
    fi ;\
  else \
    $(f03-comp-free)  ;\
  fi
endef

# --------------------------------------------------------------------
# actual compile definitions
# --------------------------------------------------------------------

define cc-comp
  ( $(SHELL) $(MKROOT)/cc_compile.ksh "$(CC_COMPILE)" "$(BUILDARCH)" $<  || { exit 1; } )
endef

define cxx-compile
    \rm -f $@ ;\
    \echo $(CXX) $(CCFLAGS) $(CXXFLAGS) $(INCDEPC) $(CPPCLAGS) $(CCPPDEFPROJ) -c $< ;\
    $(CXX) $(CCFLAGS) $(CXXFLAGS) $(INCDEPC) $(CPPCLAGS) $(CCPPDEFPROJ)	-c $< 1> $(*F).list 2>&1 || { cat $(*F).list; exit 1; } ;\
    ( \touch $(dir $<)/$(*F).o )
endef

define f90-comp-free
    \rm -f $(*F).o $(*F).$(FMODEXT) `echo $(*F)|tr a-z A-Z`.$(FMODEXT);\
    \echo $(FC) $(F90FREE) $(FF90SUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< ;\
    $(FC) $(F90FREE) $(FF90SUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
    [ -f $(TMPMOD)/$(*F).$(FMODEXT) ] && ( \mv -f $(TMPMOD)/$(*F).$(FMODEXT) $(dir $<) ) ;\
    [ -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) ] && ( \mv -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<) ; \ln -s $(dir $<)`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<)$(*F).$(FMODEXT) ) ;\
    ( $(DIFF) $(*F).o $(dir $<)/$(*F).o 1>/dev/null 2>&1 ) || ( \mv -f $(*F).o $(dir $<) ) ;\
    ( \touch $(dir $<)/$(*F).o )
endef

define f90-comp-freeauto
    \rm -f $(*F).o $(*F).$(FMODEXT) `echo $(*F)|tr a-z A-Z`.$(FMODEXT);\
    \echo $(FC) $(F90FREE) $(F90AUTO) $(FF90SUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< ;\
    $(FC) $(F90FREE) $(F90AUTO) $(FF90SUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
    [ -f $(TMPMOD)/$(*F).$(FMODEXT) ] && ( \mv -f $(TMPMOD)/$(*F).$(FMODEXT) $(dir $<) ) ;\
    [ -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) ] && ( \mv -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<) ; \ln -s $(dir $<)`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<)$(*F).$(FMODEXT) ) ;\
    ( $(DIFF) $(*F).o $(dir $<)/$(*F).o 1>/dev/null 2>&1 ) || ( \mv -f $(*F).o $(dir $<) ) ;\
    ( \touch $(dir $<)/$(*F).o )
endef

define f03-comp-free
    \rm -f $(*F).o $(*F).$(FMODEXT) `echo $(*F)|tr a-z A-Z`.$(FMODEXT);\
    \echo $(FC03) $(F03FREE) $(FF03SUFFIX) $(F03FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< ;\
    $(FC03) $(F03FREE) $(FF03SUFFIX) $(F03FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
    [ -f $(TMPMOD)/$(*F).$(FMODEXT) ] && ( \mv -f $(TMPMOD)/$(*F).$(FMODEXT) $(dir $<) ) ;\
    [ -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) ] && ( \mv -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<) ; \ln -s $(dir $<)`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<)$(*F).$(FMODEXT) ) ;\
    ( $(DIFF) $(*F).o $(dir $<)/$(*F).o 1>/dev/null 2>&1 ) || ( \mv -f $(*F).o $(dir $<) ) ;\
    ( \touch $(dir $<)/$(*F).o )
endef

define f03-comp-freeauto
    \rm -f $(*F).o $(*F).$(FMODEXT) `echo $(*F)|tr a-z A-Z`.$(FMODEXT);\
    \echo $(FC03) $(F03FREE) $(F03AUTO) $(FF03SUFFIX) $(F03FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< ;\
    $(FC03) $(F03FREE) $(F03AUTO) $(FF03SUFFIX) $(F03FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
    [ -f $(TMPMOD)/$(*F).$(FMODEXT) ] && ( \mv -f $(TMPMOD)/$(*F).$(FMODEXT) $(dir $<) ) ;\
    [ -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) ] && ( \mv -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<) ; \ln -s $(dir $<)`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<)$(*F).$(FMODEXT) ) ;\
    ( $(DIFF) $(*F).o $(dir $<)/$(*F).o 1>/dev/null 2>&1 ) || ( \mv -f $(*F).o $(dir $<) ) ;\
    ( \touch $(dir $<)/$(*F).o )
endef

define f-comp-fixed
    \rm -f $(*F).o $(*F).$(FMODEXT) `echo $(*F)|tr a-z A-Z`.$(FMODEXT);\
    \echo $(FC) $(F90FIXED) $(FFSUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< ;\
    $(FC) $(F90FIXED) $(FFSUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
    [ -f $(TMPMOD)/$(*F).$(FMODEXT) ] && ( \mv -f $(TMPMOD)/$(*F).$(FMODEXT) $(dir $<) ) ;\
    [ -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) ] && ( \mv -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<) ; \ln -s $(dir $<)`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<)$(*F).$(FMODEXT) ) ;\
    ( $(DIFF) $(*F).o $(dir $<)/$(*F).o 1>/dev/null 2>&1 ) || ( \mv -f $(*F).o $(dir $<) )
endef

define f-comp-fixedauto
    \rm -f $(*F).o $(*F).$(FMODEXT) `echo $(*F)|tr a-z A-Z`.$(FMODEXT);\
    \echo $(FC) $(F90FIXED) $(F90AUTO) $(FFSUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< ;\
    $(FC) $(F90FIXED) $(F90AUTO) $(FFSUFFIX) $(F90FLAGS) $(INCBOTH) $(CPPFLAGS) $(CPPDEFPROJ) -c $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
    [ -f $(TMPMOD)/$(*F).$(FMODEXT) ] && ( \mv -f $(TMPMOD)/$(*F).$(FMODEXT) $(dir $<) ) ;\
    [ -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) ] && ( \mv -f $(TMPMOD)/`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<) ; \ln -s $(dir $<)`echo $(*F)|tr a-z A-Z`.$(FMODEXT) $(dir $<)$(*F).$(FMODEXT) ) ;\
    ( $(DIFF) $(*F).o $(dir $<)/$(*F).o 1>/dev/null 2>&1 ) || ( \mv -f $(*F).o $(dir $<) )
endef

define h-comp
   ( \cat $(dir $<)/$(*F).h 2>/dev/null | \cksum 1> $(*F).ok 2>/dev/null ) && \
   ( ( $(DIFF) $(*F).ok $(dir $<)/$(*F).ok 1>/dev/null 2>&1 ) || \
   ( \mv -f $(*F).ok $(dir $<) ) ) || true
endef

define mkdir-save-c-codes
  [[ -d __saved_c_codes__ ]] || \mkdir -m 755 __saved_c_codes__ 2>/dev/null || :
endef

define save-c-codes
  ( $(call mkdir-save-c-codes) ; \
    \mv $(1) __saved_c_codes__ 2>/dev/null || : )
endef

define ddlu-comp
  $(call mkdir-save-c-codes) ;\
  \rm -f $(ODBASE).ddl_ $(ODBASE).h $(ODBASE)*.c $(*F).list ;\
  \echo $(ODB_COMPILE_DDL) -c $<;\
        $(ODB_COMPILE_DDL) -c $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
  \rm -f $(ODBASE)*.o $(ODBASE)*.c $(*F).list ;\
  $(SHELL) $(MKROOT)/odb_create_static_stubb.ksh $(ODBASE) [a-z]*.sql ;\
  $(SHELL) $(MKROOT)/cc_compile.ksh "$(CC_COMPILE)" "$(BUILDARCH)" $(ODBASE)_Sstatic.c || { exit 1; } ;\
  \cp $(ODBASE).h $(ODBASE).ddl_ $(ODBASE)_Sstatic.c __saved_c_codes__ 2>/dev/null || :
endef

define ddl-comp
  \mv $(ODBASE).ddl_ Saved_$(ODBASE).ddl_ 2>/dev/null || : ;\
  \mv $(ODBASE).h    Saved_$(ODBASE).h    2>/dev/null || : ;\
  \rm -f $(ODBASE).c $(ODBASE)_T_*.c $(*F).list ;\
  \echo $(ODB_COMPILE_DDL) $<;\
        $(ODB_COMPILE_DDL) $< 1> $(*F).list 2>&1 || { cat $(*F).list ; \rm -f Saved_$(ODBASE).*; exit 1 ; } ;\
  \rm -f $(ODBASE).o $(ODBASE)_T_*.o $(*F).list ;\
  $(DIFF) $(ODBASE).ddl_ Saved_$(ODBASE).ddl_ && \mv Saved_$(ODBASE).ddl_ $(ODBASE).ddl_ || : ;\
  $(DIFF) $(ODBASE).h    Saved_$(ODBASE).h    && \mv Saved_$(ODBASE).h    $(ODBASE).h    || : ;\
  \rm -f Saved_$(ODBASE).* ;\
  $(SHELL) $(MKROOT)/cc_compile.ksh "$(CC_COMPILE)" "$(BUILDARCH)" $(ODBASE).c $(ODBASE)_T_*.c || { exit 1; } ;\
  $(call save-c-codes,$(ODBASE).c $(ODBASE)_T_*.c) ;\
  \cp $(ODBASE).h $(ODBASE).ddl_ __saved_c_codes__ 2>/dev/null || :
endef

define sql-comp
  \rm -f $(*F).c $(*F).list ;\
  f=$(shell echo $< | perl -pe 's/(.*?)_//') ;\
  \echo $(ODB_COMPILE_SQL) $$f ;\
        $(ODB_COMPILE_SQL) $$f 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
  \rm -f $(*F).o $(*F).list ;\
  $(SHELL) $(MKROOT)/cc_compile.ksh "$(CC_COMPILE)" "$(BUILDARCH)" $(*F).c || { exit 1; } ;\
  $(call save-c-codes,$(*F).c) ;\
  if [[ ! -f $(ODBASE)_Sstatic.c ]] ; then \
    $(SHELL) $(MKROOT)/odb_create_static_stubb.ksh $(ODBASE) [a-z]*.sql ;\
    \rm -f $(ODBASE)_Sstatic.o ;\
    $(SHELL) $(MKROOT)/cc_compile.ksh "$(CC_COMPILE)" "$(BUILDARCH)" $(ODBASE)_Sstatic.c || { exit 1; } ;\
    \cp $(ODBASE)_Sstatic.c __saved_c_codes__ 2>/dev/null || : ;\
  fi
endef

define yacc-comp
  \rm -f $(*F).c $(*F).list ;\
  \echo $(YACC) $<;\
        $(YACC) $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
  \ls -l y.tab.c y.tab.h || { echo "Fundamental files y.tab.c and/or y.tab.h were generated"; exit 1 ; } ;\
  \echo mv y.tab.c $(*F).c ;\
  \mv y.tab.c $(*F).c 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
  $(SHELL) $(MKROOT)/cc_compile.ksh "$(CC_COMPILE)" "$(BUILDARCH)" $(*F).c || { exit 1; } ;\
  $(call save-c-codes,$(*F).c)
endef

define lex-comp
  \rm -f $(*F).c $(*F).list ;\
  \echo $(LEX) $<;\
        $(LEX) $< 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
  \echo mv lex.yy.c $(*F).c ;\
  \mv lex.yy.c $(*F).c 1> $(*F).list 2>&1 || { cat $(*F).list ; exit 1 ; } ;\
  $(SHELL) $(MKROOT)/cc_compile.ksh "$(CC_COMPILE)" "$(BUILDARCH)" $(*F).c || { exit 1; } ;\
  $(call save-c-codes,$(*F).c)
endef

# --------------------------------------------------------------------
# --- TARGETS --------------------------------------------------------
# --------------------------------------------------------------------

# targets without associated file with the same name
.PHONY: info make-src make make-r all allloc allloc_c all_c infoloc build buildloc buildloc_c depend alldepend alldependency dependency clean-depend tar lib tarloc arloc buildtar buildar buildtarloc buildarloc tasklist objsrcinfo alldependanal dependanal do_nothing 

# all SRC objects compiled + dependencies in current level and below
all:	
	@echo "Running 'all' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) allloc dotmake || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }

# all SRC objects compiled + dependencies in current level only
allloc: objsrcinfo $(OBJS) $(TARGETS)
	@echo "allloc: up-to-date"

objsrcinfo:
	@pwd ; echo "OBJS=$(OBJS)" ; echo "SRC=$(SRC)" ; echo "TARGETS=$(TARGETS)"

# all SRC objects compiled in current level and below
all_c:
	@echo "Running 'all_c' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) allloc_c || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }

# all SRC objects compiled in current level only
allloc_c: $(OBJS) $(HOBJS) $(TARGETS)
	@echo "allloc_c: up-to-date"

# all SRC info + dependencies in current level only
infoloc: info depend $(OBJS) $(HOBJS) $(TARGETS)
	@echo "infoloc: up-to-date"

# all SRC objects gathered in the project library in current level and below
tar:
	@echo "Running 'tar' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) tarloc || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }
lib:
	@echo "Running 'lib' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) arloc || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }

# all SRC objects gathered in the project library in current level only
tarloc: $(OBJS) $(TARGETS)
	@echo "Running 'tarloc' ..."
	@if [ "$<" != "" ] ; then ( [ -f $(LIB) ] && $(MKTARU) $? || $(MKTARC) $? ) ; fi

arloc: $(OBJS) $(TARGETS)
	@echo "Running 'arloc' ..."
	@if [ "$<" != "" ] ; then ( [ -l $(LIBA) ] && rm -f $(LIBA) ; [ -f $(LIBA) ] && $(MKLIBU) $? || $(MKLIBC) $? ) ; fi

# --- Targets from ALLSRC

# all ALLSRC objects compiled + dependencies in current level and below
build:
	@echo "Running 'build' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) buildloc || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }

# all ALLSRC objects compiled + dependencies in current level only
buildloc: $(ALLOBJS) $(HOBJS) $(TARGETS)
	@echo "buildloc: up-to-date"

# all ALLSRC objects compiled in current level only
buildloc_c: $(ALLOBJS) $(HOBJS) $(TARGETS)
	@echo "buildloc_c: up-to-date"

# all ALLSRC objects gathered in the project library in current level and below
buildtar:
	@echo "Running 'buildtar' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) buildtarloc || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }

buildar:
	@echo "Running 'buildar' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) buildarloc || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }

# all ALLSRC objects gathered in the project library in current level only
buildtarloc: $(ALLOBJS) $(TARGETS)
	@echo "Running 'buildtarloc' ..."
	@if [ "$<" != "" ] ; then ( [ -f $(LIB) ] && $(MKTARU) $? || $(MKTARC) $? ) ; fi

buildarloc: $(ALLOBJS) $(TARGETS)
	@echo "Running 'buildarloc' ..."
	@if [ "$<" != "" ] ; then ( [ -f $(LIBA) ] && $(MKLIBU) $? || $(MKLIBC) $? ) ; fi

# uncomment this line to have your own targets
# -include Makefile.targets

# setup make environment
make:
	@echo "Creating links to $(MKROOT)/Makefile for PROJECT=\"$(PROJECT)\" TASK=\"$(TASK)\" "
	@perl -w $(MKROOT)/perl/findbr.pl . "( \ln -s $(MKROOT)/Makefile . 2>/dev/null || : ; ) || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }

make-r: make

# find all SRC targets to be recompiled, interaction with clearcase
make-src:
	@echo "Running 'make-src' ..."
	@$(SHELL) $(MKROOT)/findbin_mk.ksh -T $(TASK) -t $(TMPMOD) -d $(DROOT)/$(CYCLE) -r $(CCRD) -e "$(CCEXCLUDE_FILES)" $(VPATH) > Makefile.$(MKLOC).src.$(TASK) || { echo "error in $@ " ; exit 1 ; }

make-src-r:
	@echo "Running make-src-r"
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) make-src || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }
	@echo "make-src-r: up-to-date"

dotmake-r:
	@echo "Running dotmake-r"
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) dotmake || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }
	@echo "dotmake-r: up-to-date"

dotmake: $(DOTMAKE)
	@echo "Running 'dotmake' ..."
	@if [ $(NATIVE) = true ] ; then $(prep-comp-all) ; fi


# info about compile environment
info:
	@echo "info:"
	@echo "FC        = $(FC)"
	@echo "CC        = $(CC)"
	@echo "CXX       = $(CXX)"
	@echo "BUILDARCH = $(BUILDARCH)"
	@echo "WORKDIR   = $(PWD)"
	@echo "SRC       = $(SRC) $(DOTH)"
	@echo "ALLSRC    = $(ALLSRC) $(DOTH)"
	@echo "VPATH     = $(VPATH)"
	@echo "DOTMAKE   = $(DOTMAKE)"
	@echo "TMPMOD    = $(TMPMOD)"

info-r:
	@echo "Running 'info-r' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) info"

# old, for recursive make calls of subdirs, replaced by perl-script
# subdirs:
#	@sublist="$(SUBDIRS)"; for dir in $$sublist; do $(MAKE) -C $$dir $(MAKEOPTS); done

# all SRC dependencies (forward and recursive)
depend:
	@echo "Running 'depend' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) dependency || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }
	@echo depend: checked

# all ALLSRC dependencies (forward and recursive)
alldepend:
	@echo "Running 'alldepend' ..."
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) alldependency || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }
	@echo alldepend: checked

alldependency: $(ALLSRC) $(DOTH)
	@echo "Running 'alldependency' for PROJECT=\"$(PROJECT)\" TASK=\"$(TASK)\" in $(PWD)"
	@if [ "$<" != "" ] ; then \
	  echo "update dependencies for $< etc. ..." ;\
	 ( perl -w $(MKROOT)/perl/depend.pl $? ) || { echo \"error in $(MAKE) ... $@ \" ; exit 1 ; } ;\
	 ( export VPATH="$(VPATH)" ; perl -w $(MKROOT)/perl/depend_casefix.pl $? ) || { echo \"error in $(MAKE) ... $@ \" ; exit 1 ; } ;\
	fi

dependency: $(SRC) $(DOTH)
	@echo "Running 'dependency' for PROJECT=\"$(PROJECT)\" TASK=\"$(TASK)\" in $(PWD)"
	@if [ "$<" != "" ] ; then \
	  echo "update dependencies for $< etc. ..." ;\
	  ( perl -w $(MKROOT)/perl/dependanal.pl  -vpath "$(VPATH)" -project $(PROJECT) -task $(TASK) -forward_depend false $? ) || { echo \"error in $(MAKE) ... $@ \" ; exit 1 ; } ;\
	fi
	@echo "dependency : Complete"

recdepend:
	@echo "Running 'recdepend' ..."
	@perl -w $(MKROOT)/perl/recursive_bins.pl -r $(CCRD) -b $(MKDEPENDBINPATH) $(VPATH) || { echo \"error in $(MAKE) ... $@ \" ; exit 1 ; }
	@echo "recdepend : Complete"

# Following 4 rules used for creating forward dependencies
alldependanal: $(ALLSRCFILE)
	@echo "Running 'alldependanal' for PROJECT=\"$(PROJECT)\" TASK=\"$(TASK)\" in $(PWD)"
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) dependanal || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }
	@echo "alldependanal : Complete"
	
dependanal: $(ALLSRC) $(DOTH)
	@echo "Running 'dependanal' for PROJECT=\"$(PROJECT)\" TASK=\"$(TASK)\" in $(PWD)"
	@if [ "$<" != "" ]; then \
	  ( perl -w $(MKROOT)/perl/dependanal.pl -vpath "$(VPATH)" -project $(PROJECT) -task $(TASK) -forward_depend $(DO_FORWARD_DEPEND) -bin_path ${MKDEPENDBINPATH} $? ) || { echo \"error in $(MAKE) ... $@ \" ; exit 1 ; } ;\
	fi
	@echo "dependanal : Complete"
	
recdependall:
	@echo "Running 'recdependall' ..."
	@echo "  PROJECT_TASKLIST = $(PROJECT_TASKLIST)"
	@perl -w $(MKROOT)/perl/recdepend.pl -projtasklist "$(PROJECT_TASKLIST)" -root $(TMP) || { echo \"error in $(MAKE) ... $@ \" ; exit 1 ; }
	@echo "recdependall : Complete"	

# Cleaning targets
clean:
	@echo "Running 'clean' ..."
	-\rm -f *.o *.ok *.list *.ddl_ *.$(FMODEXT) $(LIB) $(LIBA) $(ALLSRCFILE)

clean-r:
	@echo "Running 'clean-r' ..."
	@echo "$(SUBDIRS): rm -f *.o *.ok *.list *.ddl_ *.$(FMODEXT) $(LIB) $(LIBA)"
	-@perl -w $(MKROOT)/perl/findbr.pl . "( \rm -f *.o *.ok *.list *.ddl_ *.$(FMODEXT) $(LIB) $(LIBA) || : )"

# Cleaning dependencies
clean-depend:
	@echo "Running 'clean-depend' ..."
	-\rm -f *.dep*

clean-depend-r:
	@echo "Running 'clean-depend-r' ..."
	-@perl -w $(MKROOT)/perl/findbr.pl . "( \rm -f *.dep* || : )"

# Deliver the contents of the TASKLIST-variable
tasklist:
	@echo $(TASKLIST)

# --------------------------------------------------------------------
# --- build executables, requires include Makefile.loc.abs
# --------------------------------------------------------------------

makeabs: prepabs linkabs
	@echo "makeabs: up-to-date"

prepabs:
	@echo "Running 'prepabs' ..."
	mkdir -p -m 755 $(BINS) ; pwd
	@echo "ABS=$(ABS)"
	if [[ -f $(LIBA) ]] ; then \
	$(AR) $(ARFLAGSX) $(LIBA) $(ABS) ; else \
	$(AR) $(ARFLAGSX) $(XLIB)/lib$(TASK).a $(ABS) ; fi

linkabs: $(ABS)
	@echo "Running 'linkabs' ..."
	@echo "ABS=$(ABS)"
	@echo "BUILD_ABS=$(BUILD_ABS)"
	$(foreach file,$?,$(BUILD_ABS))

# --------------------------------------------------------------------
# Rules to build info file
# Info file describes all the projects/tasks and their files for compilation
# and is required by the dependency analysis steps (alldependanal etc.)
# --------------------------------------------------------------------

genallsrcfile:  $(ALLSRCFILE)

$(ALLSRCFILE):
	@echo "Creating source information file : $(ALLSRCFILE)"
	@-\rm -f $(ALLSRCFILE)
	@\cd $(CCRD)
	@echo "ROOTDIR:$(CCRD)" >> $(ALLSRCFILE)
	@echo "ALLPROJECTS:$(ALLPROJECTS)" >> $(ALLSRCFILE)
	@for project in $(ALLPROJECTS); do \
	   \cd $(CCRD)/$$project ;\
	   if [ -f Makefile ]; then \
             $(MAKE) $(MAKEOPTS) PROJECT=$$project AddSrcForProject ;\
	   fi ;\
	 done
	@echo "Completed creation of source information file"

AddSrcForProject:
	@echo "AddSrcForProject (PROJECT=$(PROJECT))"
	@\cd $(CCRD)/$(PROJECT)
	@echo "VPATH:$(PROJECT):$(VPATH)" >> $(ALLSRCFILE)
	@echo "TASKLIST:$(PROJECT):$(TASKLIST)" >> $(ALLSRCFILE)
	@for task in $(TASKLIST); do \
	  $(MAKE) $(MAKEOPTS) TASK=$$task AddSrcForTask ;\
	done
	@echo "Completed AddSrcForProject (PROJECT=$(PROJECT))"
	
AddSrcForTask:
	@echo "ODBASE:$(PROJECT):$(TASK):$(ODBASE)" >> $(ALLSRCFILE)
	@perl -w $(MKROOT)/perl/findbr.pl . "$(MAKE) $(MAKEOPTS) AddSrcForTaskDir || { echo \"error in $@ \" ; exit 1 ; }" || { echo \"error in $(MAKE) ... $@\" ; exit 1 ; }
	
AddSrcForTaskDir:
	@if [ "$(ALLSRC)$(DOTH)" != "" ]; then \
	  echo "ALLFILES:$(PROJECT):$(TASK):`pwd`:$(ALLSRC) $(DOTH)" >> $(ALLSRCFILE); \
	fi

# --------------------------------------------------------------------
# Do nothing (also known as "foo") dependency
# --------------------------------------------------------------------

do_nothing:
	@echo " " >/dev/null

# --------------------------------------------------------------------
# --- Implicit rules
# --------------------------------------------------------------------

% :: %,v
% :: RCS/%,v
% :: RCS/%
% :: s.%
% :: SCCS/s.%

# Header files

%.ok: %.h
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(h-comp) ; fi

#
# YACC & LEX specific matters (for ODB/SQL & Blacklist compilers' compilation)
#

%.o : %.y
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(yacc-comp) ; fi

%.o : %.l
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(lex-comp) ; fi

#
# ODB/SQL specific rules to compile Data Definition Layouts (ddl) and queries/views (SQL)
#

%.o : %.ddl
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(ddl-comp) ; fi

%.o : %.sql
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(sql-comp) ; fi

%.ddl_ %.h : %.ddl
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(ddlu-comp) ; fi

#
# Fortran, C and C++ compilation
#

%.o : %.c
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(cc-comp) ; fi

%.o : %.cc
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(cxx-compile) ; fi

%.o %.$(FMODEXT)  : %.F
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(f-compile) ; fi


# this rule always makes it compile all the modules
# unless all the dependant files are older (in particular tsmbkind.ok causes recompilation)!!!
# conclusion: online .mod files have to be newer than source .F90 in ClearCase !

%.o %.$(FMODEXT) : %.F90
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(f90-compile) ; fi

%.o %.$(FMODEXT) : %.F03
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(f03-compile) ; fi


%.o %.$(FMODEXT) : %.f
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(f90-compile) ; fi

%.o %.$(FMODEXT) : %.f90
	@if [ $(NATIVE) = true ] ; then $(prep-comp) ; else $(f90-compile) ; fi
# --------------------------------------------------------------------
# --- include dependencies, necessary for the successful make process
# --------------------------------------------------------------------

ifdef INCVPATH
-include $(INCVPATH)
endif

# --------------------------------------------------------------------
# --- End of Makefile
# --------------------------------------------------------------------
