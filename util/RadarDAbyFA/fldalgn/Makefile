
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = FAbyRadar.f90 FldAlgnByLevel.f90 \
        CheckConvergenceByLevel.f90 \
        SourceTermByLevel.f90 \
        SolveALgnEq_gsl.f90 \
        DisplaceProxy2.f90 \
        DragOtherFields.f90 \
        CheckConvergence2.f90 \
        SmoothFLD.f90 \
        DisplaceFLD.f90 \
        DefLPF.f90 \
        EvaluateFA.f90

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#

default: $(FOBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o
 
clean:
	@echo cleaning fldalgn
	-rm -f *.o *.i
 
# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90 .F90

.F90.o :
	$(FC) $(FFLAGS) -I../mod -c $<

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<
