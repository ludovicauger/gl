
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = Fnorm.f90 PostProcessFields.f90 dumpfield2grads.f90 \
        RadarThinning.f90 PseudoAMDRProc.f90 RadarObsProc.f90 Overlap.f90

FOBJS = $(FSRCS:.f90=.o)

# C sources

CSRCS = 

COBJS = $(CSRCS:.c=.o)
        
# -------------------------------
#
default: $(FOBJS) $(COBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a $(FOBJS) $(COBJS) 

# ---------------------------------------------------------------------------

clean:
	@echo cleaning util 
	-rm -f *.o *.i

# ---------------------------------------------
# suffix rules
#
.SUFFIXES : .o .f90 .c

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<

.c.o :
	$(CC) -I$(GSL_INCLUDE) -c $<
