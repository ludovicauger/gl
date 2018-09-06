
LIBRARIES	=	libfsqlite.a \

all:	$(LIBRARIES)

libfsqlite.a:	fsqlite.o csqlite.o
	ar r libfsqlite.a fsqlite.o csqlite.o

fsqlite.o:	fsqlite.f90
	$(FC) -c $(FFLAGS) -I $(SQLITE3_INC) fsqlite.f90

csqlite.o:	csqlite.c
	$(CC) -c $(CFLAGS) -I $(SQLITE3_INC) csqlite.c

clean:
	rm -f *.o
	rm -f *.mod
	rm -f libfsqlite.a
