
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = differences.f90 \
        differences_gsl.f90 \
        InterpVert.f90 \
        Intp.f90 
 
FOBJS = $(FSRCS:.f90=.o)

# C sources

CSRCS = gslw2fft.c

COBJS = $(CSRCS:.c=.o)
        
# -------------------------------
#
default: $(FOBJS) $(COBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a $(FOBJS) $(COBJS) 

# ---------------------------------------------------------------------------

clean:
	@echo cleaning geotr 
	-rm -f *.o *.i

# ---------------------------------------------
# suffix rules
#
.SUFFIXES : .o .f90 .c

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<

.c.o :
	$(CC) -I$(GSL_INCLUDE) -c $<
