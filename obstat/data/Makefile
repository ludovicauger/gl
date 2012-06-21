# A Makefile that updates the f90 obstat executable.
# Must be executed in the same directory as the source files.
#
#    F. Bouttier ECMWF Aug 98 (with help from Baudouin)

SHELL=/bin/sh
RM=rm -f

# use the -e option of make to override these settings
MODPATH=../module
MODMAKE=../data/Makemodule
include ../data/config.$(ARCH)
F90LIB= $(EMOSLIB) $(MAGLIB)
LIB=libobstat.a


SRC= abor1.f90 \
        allocsoft.f90 \
	bucoord.f90 \
	buopen.f90 \
	buprintbox.f90 \
	buprtdebug.f90 \
	buread.f90 \
        bustatid.f90 \
	buxtract.f90 \
	copysoft.f90 \
	countlist.f90 \
	defaxis.f90 \
	dummyodb.f90 \
	inibufr.f90 \
	inigene.f90 \
	iniglob.f90 \
	inihard.f90 \
	inisoft.f90 \
	inisoftarea.f90 \
	inisoftdef.f90 \
	inisoftest.f90 \
	inisoftstat.f90 \
	loadcfg.f90 \
	matcharea.f90 \
        mergesoft.f90 \
	obstat.f90 \
	plothis.f90 \
	plotrms.f90 \
	plotrmsbias.f90 \
	plotusage.f90 \
	plotime.f90 \
	plotcov.f90 \
	plotsoft.f90 \
	prthard.f90 \
	prtobs.f90 \
	updhard.f90 \
	updsoft.f90 \
        winditem.f90 \
	writesoft.f90 \
	wrsoftdef.f90
OBJ=${SRC:.f90=.o}

MODSRC= bufrcodes.f90 bufrvar.f90 general.f90 globvar.f90 \
         obsdata.f90 stathard.f90 statsoft.f90
MODOBJ=${MODSRC:.f90=.o}

# f90 module objects (.o and .mod files) are needed both for f90 and for ld.
# Their update time is in file _datemodules.
# The module sources come from directory $(MODPATH).
# We don't use the .f90.o rule for modules to ensure _datemodules is touched.

target : obstat.x

obstat.x : _datemodules $(LIB) obstat.o
	$(RM) $@
	$(F90) $(F90FLAGS) -o $@ obstat.o $(LIB) $(F90LIB)

$(LIB) : _datemodules $(OBJ) $(MODOBJ)
	ar cr $@ $?

$(OBJ) : _datemodules

_datemodules : $(MODSRC)
	$(F90) -c $(F90FLAGS) $(MODSRC)
	touch _datemodules

$(MODSRC) :
	ln -f $(MODPATH)/$@ $@

.f90.o:
	$(F90) -c $(F90FLAGS) $<

.SUFFIXES : .f90

clean :
	$(RM) $(OBJ) $(LIB) $(MODOBJ) $(MODSRC) *.mod _datemodules core obstat.x

