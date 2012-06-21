include ../build/config.fixed.$(ARCH)
include ../build/options.$(ARCH)

SRCF	=	oldcma_close.F oldcma_open.F oldcma_read.F oldcma_rewind.F oldcma_write.F \
		oldcma_get_address.F oldcma_set_address.F

FOBJS	=	$(SRCF:.F=.o)

.SUFFIXES :
.SUFFIXES : .F .o

.F.o:
	$(FC) $(CP_OPT) $(FFLAGS) $*.F

OBJLIB	=	libcma.a

# Object library

$(OBJLIB):	$(FOBJS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(FOBJS)

all:	$(FOBJS)
