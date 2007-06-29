 FC = xlf90
 LD = xlC
 FFLAGS  =   -w -qarch=pwr3 -g -O3 -qstrict -bnoquiet -qsuffix=f=f90
 CCFLAGS  =

 FC = ifort
 LD = ifort
 FFLAGS  =  -O2 -traceback -g -pg  -checkbounds -i4 -r8
 LDFLAGS  = -static -Bstatic
 EMOSLIB = -L/home/sm_uandr/emoslib/emos_000310 -lemosR64

all::  hirmar
 
hirmar:	
	$(FC) -c $(FFLAGS) module_types.f90 ;
	$(FC) -c $(FFLAGS) module_meta_data.f90 ;
	$(FC) -c $(FFLAGS) create_archive.f90 ;
	$(FC) -c $(FFLAGS) hirmar.f90 ;
	$(LD) $(LDFLAGS) -o hirmar.x hirmar.o create_archive.o module_types.o module_meta_data.o\
        $(EMOSLIB) $(ECLIB)
	
clean :
	rm -f *.o *.x *.mod
