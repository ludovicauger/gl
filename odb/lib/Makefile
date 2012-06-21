#
# Makefile to build C-routine part of libodb.a
#

FCEXT	=F90

include $(ROOT)/build/config.$(ARCH)

FOBJS	=	\
		codb_distribute.o \
		iolockdb.o	\
		uniquenumdb.o	\
		Mpesim.o \
		Errtra.o \
		Abor1.o \
		Ctxprint.o

COBJS	=	\
		ctransfer.o	\
		peinfo.o	\
		forfunc.o	\
		ctx.o		\
		cmdbkeys.o	\
		var.o		\
		CCMA_static_init.o	\
		ECMA_static_init.o	\
		ECMASCR_static_init.o	\
		PREODB_static_init.o	\
		PRESCREEN_static_init.o	\
		BUFRBASE_static_init.o	\
		alist.o		\
		codb.o		\
		errtrap.o	\
		hashing.o	\
		orlist.o	\
		prt.o		\
		static.o	\
		tracing.o	\
		twindow.o	\
		vecloops.o	\
		dd2ddl.o	\
		dynlink.o

OBJS=$(FOBJS) $(COBJS)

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

.SUFFIXES: .c .o .h .F90

all:	$(OBJS)

$(FOBJS):	$(MODOBJS)

.c.o:
	$(CC) -c $(CCINCL) $(CCFLAGS) $<

.F90.o:
	$(FC) -c $(FCINCL) $(FCFLAGS) $*.$(FCEXT)

Mpesim.o: Mpesim.F90
Errtra.o: Errtra.F90
Abor1.o: Abor1.F90
Ctxprint.o: Ctxprint.F90
codb_distribute.o: codb_distribute.F90
uniquenumdb.o: uniquenumdb.F90
iolockdb.o: iolockdb.F90
ctransfer.o: ctransfer.c $(INCL)/odb.h
peinfo.o: peinfo.c $(INCL)/odb.h
forfunc.o: forfunc.c $(INCL)/odb.h
ctx.o: ctx.c $(INCL)/odb.h
cmdbkeys.o: cmdbkeys.c $(INCL)/odb.h
var.o: var.c $(INCL)/odb.h
CCMA_static_init.o: CCMA_static_init.c
ECMA_static_init.o: ECMA_static_init.c
ECMASCR_static_init.o: ECMASCR_static_init.c
PREODB_static_init.o: PREODB_static_init.c
PRESCREEN_static_init.o: PRESCREEN_static_init.c
BUFRBASE_static_init.o: BUFRBASE_static_init.c
alist.o: alist.c $(INCL)/odb.h
dynlink.o: dynlink.c $(INCL)/odb.h
errtrap.o: errtrap.c $(INCL)/odb.h
hashing.o: hashing.c $(INCL)/odb.h
orlist.o: orlist.c $(INCL)/odb.h
prt.o: prt.c $(INCL)/odb.h
static.o: static.c $(INCL)/odb.h
tracing.o: tracing.c $(INCL)/odb.h
twindow.o: twindow.c $(INCL)/odb.h
dd2ddl.o: dd2ddl.c $(INCL)/odb.h
codb.o: codb.c $(INCL)/odb.h $(INCL)/codb.h

vecloops.o: vecloops.c $(INCL)/odb.h $(INCL)/pcma_extern.h
	$(VCC) -c $(CCINCL) $(VCCFLAGS) vecloops.c

clean:
	-rm -f *.o
	-rm -f *.lst
	-rm -f *~
