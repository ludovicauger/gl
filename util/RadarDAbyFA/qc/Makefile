
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = VrFilt.f90 CalRef.f90 

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#
default: $(FOBJS) 
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o

# ---------------------------------------------------------------------------

clean:
	@echo cleaning qc
	-rm -f *.o 

# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $< 
 
