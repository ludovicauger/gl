
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = DistributeFields.f90 FieldAligment.f90 CNactiveRadars.f90 SendFields.f90 ReceiveFields.f90 GatherFields.F90 \
        DistributeRadarObs.f90 DistributePseudoAMDRObs.f90 \
        DistributeSPFields.f90 GatherSPFields.F90 SendSPFields.f90 ReceiveSPFields.f90 \
        ReceiveSP_W_Field.f90 SendSP_W_Field.f90

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#
default: $(FOBJS) 
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o

# ---------------------------------------------------------------------------

clean:
	@echo cleaning mpi
	-rm -f *.o 

# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90 .F90

.f90.o :
	$(FC) $(FFLAGS) -I../mod $(INCGL) -c $< 

.F90.o :
	$(FC) $(FFLAGS) -I$(ROOTDIR)/include/ -I../mod $(INCGL) -c $<
 
