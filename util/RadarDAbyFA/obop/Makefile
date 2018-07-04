
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = mygppref.f90 radarobop.f90 \
        mygprcp1.f90 mygprcp2.f90 \
        mygpxyb.f90 \
        mygpgeo.f90 mygpgw.f90 \
        WeightFun4.f90 \
        MFdopplsim.f90 mydopplsim2.f90 myreflectsimX.f90 myreflectsim.f90 PreProcessFields.f90 \
        ref_eqv.F90 mygprh.F90 

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#

default: $(FOBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o
 
clean:
	@echo cleaning obop
	-rm -f *.o *.i
 
# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90 .F90

.F90.o :
	$(FC) $(FFLAGS) -I$(ROOTDIR)/include/ -I../mod -c $<

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<
