
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = CalQWdist.f90 DataVoidAreas.f90 DataVoidAreasREF.f90 DataVoidAreasWND.f90 connectivity.f90

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#

default: $(FOBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o
 
clean:
	@echo cleaning cls 
	-rm -f *.o *.i
 
# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90 .F90

.F90.o :
	$(FC) $(FFLAGS) -I../mod -c $<

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<
