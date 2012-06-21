#
# Makefile to build the F90-routine part of libodb.a
#

FCEXT	=F90

include $(ROOT)/build/config.$(ARCH)

OBJS	=	\
		Bigdiff.o \
		Cmadiff.o \
		Odbtools.o \
		mypoolsdb.o	\
		shuffle_rest.o	\
		matchupdb.o	\
		prtarraydb.o	\
		ctxprint.o	\
		rlnkdb.o	\
		nputdb.o	\
		ngetdb.o	\
		ctxinitdb.o	\
		ctxgetdb.o	\
		ctxputdb.o	\
		abortdb.o	\
		addviewdb.o	\
		array_bounds_db.o	\
		ccma2odb.o	\
		closedb.o	\
		cma2odb_rest.o	\
		ecma2odb.o	\
		ecma2odb_rest.o	\
		getactivedb.o	\
		getatdb.o	\
		initmdb.o \
		intcoldb.o \
		isopendb.o	\
		lnkdb.o	\
		lnkdb2.o	\
		mapdb.o	\
		mapvardb.o	\
		obsproc_init.o	\
		odb2ecma.o	\
		odb2ecma_info.o	\
		odb2ecma_len.o	\
		odb2ecma_rest.o	\
		opendb.o	\
		putatdb.o	\
		setactivedb.o	\
		shuffledb.o	\
		swapoutdb.o	\
		tslotdb.o	\
		unmapdb.o	\
		to_odb.o \
		to_ecma.o \
		shuffle.o \
		xchangedatadb.o

MODOBJS=\
	$(ROOT)/module/parnice1.o \
	$(ROOT)/module/parnice2.o \
	$(ROOT)/module/str.o \
	$(ROOT)/module/odbsort.o \
	$(ROOT)/module/odb.o \
	$(ROOT)/module/odbmp.o \
	$(ROOT)/module/odbutil.o \
	$(ROOT)/module/odbshared.o \
	$(ROOT)/module/context.o \
	$(ROOT)/module/stackdb.o

.SUFFIXES: .F90 .o

all:	$(OBJS)

$(OBJS):	$(MODOBJS)

.F90.o:
	$(FC) -c $(FCINCL) $(FCFLAGS) $*.$(FCEXT)

Bigdiff.o: Bigdiff.F90
Cmadiff.o: Cmadiff.F90
Odbtools.o: Odbtools.F90

to_odb.o: to_odb.F90
to_ecma.o: to_ecma.F90
shuffle.o: shuffle.F90
shuffle.o: shuffle.F90
mypoolsdb.o: mypoolsdb.F90
shuffle_rest.o: shuffle_rest.F90
matchupdb.o: matchupdb.F90
ptrarraydb.o: ptrarraydb.F90
ctxprint.o: ctxprint.F90
nputdb.o: nputdb.F90
ngetdb.o: ngetdb.F90
rlnkdb.o: rlnkdb.F90
ctxinitdb.o: ctxinitdb.F90
ctxgetdb.o: ctxgetdb.F90
ctxputdb.o: ctxputdb.F90
abortdb.o: abortdb.F90
addviewdb.o: addviewdb.F90
array_bounds_db.o: array_bounds_db.F90
ccma2odb.o: ccma2odb.F90
closedb.o: closedb.F90
cma2odb_rest.o: cma2odb_rest.F90
ecma2odb.o: ecma2odb.F90
ecma2odb_rest.o: ecma2odb_rest.F90
getactivedb.o: getactivedb.F90
getatdb.o: getatdb.F90
getdb.o: getdb.F90
initmdb.o: initmdb.F90
intcoldb.o: intcoldb.F90
isopendb.o: isopendb.F90
lnkdb.o: lnkdb.F90
lnkdb2.o: lnkdb2.F90
mapdb.o: mapdb.F90
mapvardb.o: mapvardb.F90
obsproc_init.o: obsproc_init.F90
odb2ecma.o: odb2ecma.F90
odb2ecma_info.o: odb2ecma_info.F90
odb2ecma_len.o: odb2ecma_len.F90
odb2ecma_rest.o: odb2ecma_rest.F90
opendb.o: opendb.F90
putatdb.o: putatdb.F90
putdb.o: putdb.F90
setactivedb.o: setactivedb.F90
shuffledb.o: shuffledb.F90
swapoutdb.o: swapoutdb.F90
tslotdb.o: tslotdb.F90
unmapdb.o: unmapdb.F90
xchangedatadb.o: xchangedatadb.F90

clean:
	-rm -f *.o
	-rm -f *.lst
	-rm -f *~
