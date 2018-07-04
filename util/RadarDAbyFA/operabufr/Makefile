
include $(CONFIGFILE)

# ---------------------------------------------------------------------
# C sources

CSRCS = bufr.c desc.c bitio.c rlenc.c bufr_io.c encbufr.c decbufr.c apisamp.c  apisample.c apisample_float.c 
COBJSLIB = bufr.o desc.o bitio.o rlenc.o

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = 
FOBJS = $(FSRCS:.F90=.o)

# ---------------------------------------------------------------------------

default: $(COBJSLIB)
	$(AR) $(ARFLAGS) ../lib/liboperabufr.a *.o

clean:
	@echo cleaning operabufr
	-rm -f *.o *.i

# ---------------------------------------------
.SUFFIXES : .o .c

.c.o :
	$(CC) $(CFLAGS) -I. -c $<
