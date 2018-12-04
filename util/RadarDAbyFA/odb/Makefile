
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = DoODBCCMA.F90 DoODBECMA.F90 Obs2ODB.f90 CalculateDTables.f90

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#

default: $(FOBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o
 
clean:
	@echo cleaning odb
	-rm -f *.o *.i
 
# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90 .F90

.F90.o :
	$(FC) $(FFLAGS) -I$(INCODB) -I../mod -c $<

.f90.o :
	$(FC) $(FFLAGS) -I$(INCODB) -I../mod -c $<
