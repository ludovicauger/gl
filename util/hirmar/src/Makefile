 FC = xlf90
 LD = xlC
 FFLAGS  =   -w -qarch=pwr3 -g -O3 -qstrict -bnoquiet -qsuffix=f=f90
 CCFLAGS  =

#FC = ifort
#LD = ifort
#FFLAGS  =  -O2 -traceback -g -pg  -checkbounds -i4 -r8
#LDFLAGS  =
#EMOSLIB = -L/home/sm_uandr/emoslib/emos_000310 -lemosR64

all::  hirmar
 
hirmar:	
	$(FC) -c $(FFLAGS) hirmar.f90 ;
	$(LD) $(LDFLAGS) -o hirmar.x hirmar.o \
        $(EMOSLIB) $(ECLIB)
	
clean :
	rm -f *.o *.x
