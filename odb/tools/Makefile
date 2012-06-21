#
# Makefile to build tools
#

FCEXT	=F90

EXECC	=cc

include $(ROOT)/build/config.$(ARCH)

FOBJS	=	\
		splitbufr.o \
		viewer.o \
		plotobs.o \
		cmaflptester.o \
		mrfscopy.o

COBJS	=	\
		ioassign.o \
		mr2d_create.o \
		mr2d_split.o \
		pcma_main.o

OBJS	=$(COBJS) $(FOBJS)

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

$(FOBJS):	$(MODOBJS)

.F90.o:
	$(FC) -c $(FCINCL) $(FCFLAGS) $*.$(FCEXT)

.c.o:
	$(CC) -c $(CCINCL) $(CCFLAGS) $<

splitbufr.o: splitbufr.F90
viewer.o: viewer.F90
plotobs.o: plotobs.F90
cmaflptester.o:	cmaflptester.F90
mrfscopy.o:	mrfscopy.F90

ioassign.o:	ioassign.c $(INCL)/iostuff.h $(INCL)/ioassign.h
mr2d_create.o:	mr2d_create.c $(INCL)/mr2d_hdr.h
mr2d_split.o:	mr2d_split.c $(INCL)/mr2d_hdr.h
pcma_main.o:	pcma_main.c $(INCL)/pcma.h $(INCL)/pcma_extern.h

ioassign: foobar
	(cd $(ROOT); rm -f *.o; \
	$(EXECC) $(CCINCL) -o tools/ioassign \
		tools/ioassign.c aux/io*.c ; \
		rm -f *.o)

upcma:	pcma

pcma:	foobar
	(cd $(ROOT); rm -f *.o; \
	$(EXECC) $(CCINCL) -o tools/pcma \
		tools/pcma_main.c aux/*pcma.c aux/pcma_*.c \
		aux/io*.c aux/util.c \
		-lm ; \
		rm -f *.o)
	(cd $(ROOT)/tools; [[ -f upcma ]] || ln -s pcma upcma)

foobar:

clean:
	-rm -f *.o
	-rm -f *.lst
	-rm -f *~
	-rm -f ioassign upcma pcma
