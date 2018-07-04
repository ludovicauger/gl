
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = BalanceFields.F90 GFsetup.f90 GFsetup2.f90 FAobsfor.f90 SolveMdagM.f90 CalcJcost.f90

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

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
.SUFFIXES : .o .f90 .c .F90

.f90.o :
	$(FC) $(FFLAGS) -I../mod -c $<

.F90.o :
	$(FC) $(FFLAGS) -I$(ROOTDIR)/include -I../mod/ $(INCGL) -c $<

.c.o :
	$(CC) -I$(GSL_INCLUDE) -c $<
