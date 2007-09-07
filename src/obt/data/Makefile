# A Makefile that updates the F90 obstat executable.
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


SRC= abor1.F90 \
        allocsoft.F90 \
	bucoord.F90 \
	buopen.F90 \
	buprintbox.F90 \
	buprtdebug.F90 \
	buread.F90 \
        bustatid.F90 \
	buxtract.F90 \
	cmaread.F90 \
	copysoft.F90 \
	countlist.F90 \
	defaxis.F90 \
	inibufr.F90 \
	inicma.F90 \
	inigene.F90 \
	iniglob.F90 \
	inihard.F90 \
	iniodb.F90 \
	inisoft.F90 \
	inisoftarea.F90 \
	inisoftdef.F90 \
	inisoftest.F90 \
	inisoftstat.F90 \
	loadcfg.F90 \
	matcharea.F90 \
        mergesoft.F90 \
	obstat.F90 \
	odbread.F90 \
	plothis.F90 \
	plotrms.F90 \
	plotrmsbias.F90 \
	plotusage.F90 \
	plotime.F90 \
	plotcov.F90 \
	plotsoft.F90 \
	prthard.F90 \
	prtobs.F90 \
	relhum.F90 \
	satob_odb_bufr.F90 \
	updhard.F90 \
	updsoft.F90 \
        winditem.F90 \
	writesoft.F90 \
	wrsoftdef.F90
OBJ=${SRC:.F90=.o}

MODSRC= bufrcodes.F90 bufrvar.F90 general.F90 globvar.F90 \
         obsdata.F90 stathard.F90 statsoft.F90
MODOBJ=${MODSRC:.F90=.o}

# F90 module objects (.o and .mod files) are needed both for F90 and for ld.
# Their update time is in file _datemodules.
# The module sources come from directory $(MODPATH).
# We don't use the .F90.o rule for modules to ensure _datemodules is touched.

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

.F90.o:
	$(F90) -c $(F90FLAGS) $<

.SUFFIXES : .F90

clean :
	$(RM) $(OBJ) $(LIB) $(MODOBJ) $(MODSRC) *.mod _datemodules core obstat.x

