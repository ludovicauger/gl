#
# Makefile to build fixed F90-routines for prescreen
#

include ../build/config.$(ARCH)

OBJS	=	bufr2prescreen.o \
		duplchk_ps.o \
		to_prescreen.o

INCL	=../include
FCINCL	=-I . -I $(INCL) -I $(DEFDIR)/include -I $(MODDIR)

.SUFFIXES: .F90 .o

.F90.o:
	$(FC) -c $(FCINCL) $(FCFLAGS) $<

all:	module $(OBJS)

$(OBJS): $(MODOBJS)

foo:

module: foo
	@(cd ../module; make $(OPTS) ARCH=$(ARCH))

bufr2prescreen.o: bufr2prescreen.F90
duplchk_ps.o: duplchk_ps.F90
to_prescreen.o:	to_prescreen.F90

clean:
	-rm -f *.o
	-rm -f *~
