
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = Verify.f90 PseudoImages.f90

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
	@echo cleaning ver 
	-rm -f *.o *.i

# ---------------------------------------------
# suffix rules
#
.SUFFIXES : .o .f90 .c

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<

.c.o :
	$(CC) -I$(GSL_INCLUDE) -c $<
