
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = nrbcucof.f90 nrbcuint.f90 nrlocate.f90 nrspline.f90 nrsplint.f90 nrtridag.f90
 
FOBJS = $(FSRCS:.f90=.o)

# -------------------------------
#
default: $(FOBJS) $(COBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a $(FOBJS) $(COBJS) 

# ---------------------------------------------------------------------------

clean:
	@echo cleaning nr 
	-rm -f *.o *.i

# ---------------------------------------------
# suffix rules
#
.SUFFIXES : .o .f90 .c

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<
