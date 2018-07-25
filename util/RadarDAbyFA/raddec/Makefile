
include $(CONFIGFILE)

# ---------------------------------------------------------------------
# C sources

CSRCS = aemetoperal2.c
COBJS = $(CSRCS:.c=.o) 

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = 
FOBJS = $(FSRCS:.F90=.o)

# ---------------------------------------------------------------------------

default: $(COBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o 

clean:
	@echo cleaning raddec
	-rm -f *.o *.i

# ---------------------------------------------

aemetoperal2.o : aemettemplatel2.h 
	$(CC) $(CFLAGS) -I../operabufr -c $*.c -o $*.o
