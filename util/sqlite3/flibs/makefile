ARCH=linux.gfortran.mpi
#
include ../config/config.$(ARCH)

sqlinc = ../sqlite-autoconf-3080002/include/

LIBRARIES	=	libfsqlite.a \

all:	$(LIBRARIES)

libfsqlite.a:	fsqlite.o csqlite.o
	ar r libfsqlite.a fsqlite.o csqlite.o

fsqlite.o:	fsqlite.f90
	$(FC) -c $(FFLAGS) -I $(sqlinc) fsqlite.f90

csqlite.o:	csqlite.c
	$(CC) -c $(CFLAGS) -I $(sqlinc) csqlite.c

clean:	
	$(DELETE) *$(OBJEXT)
	$(DELETE) $(PROGRAMS)
	$(DELETE) *$(MODEXT)

