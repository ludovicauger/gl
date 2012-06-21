#
# Makefile to build fixed F90-routines for preodb
#

FCEXT	=F90

include $(ROOT)/build/config.$(ARCH)

OBJS	=	cmabufr2preodb.o \
		preodb_xcheck.o \
		To_preodb.o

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

cmabufr2preodb.o: cmabufr2preodb.F90
preodb_xcheck.o: preodb_xcheck.F90
To_preodb.o: To_preodb.F90

clean:
	-rm -f *.o
	-rm -f *.lst
	-rm -f *~
