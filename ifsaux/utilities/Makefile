include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

FSOURCE	=\
copy.F copyre.F ctor.F cvar.F harray.F hvar.F iarray.F itor.F iusrcl.F ivar.F \
larray.F lvar.F mesage.F raray2.F remark2.F reseth.F reseti.F resetl.F \
resetr.F rtoc.F rtoi.F rvar.F scalei.F scaler.F signi.F signr.F \
expand21.F pack21.F

CSOURCE	=\
getcwd.c gethwm.c util_ccode.c util_iobuf.c util_numprod.c util_stat.c \
rsort32.c util_filehandler.c

FOBJECTS	=	$(FSOURCE:.F=.o)
COBJECTS	=	$(CSOURCE:.c=.o)


.SUFFIXES:
.SUFFIXES:	.o .F .c

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) $*.F

OBJLIB	=	libutilities.a

# Object library

$(OBJLIB):	$(FOBJECTS) $(COBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(FOBJECTS) $(COBJECTS)

all:	$(FOBJECTS) $(COBJECTS)

clean:
	 \rm -f $(OBJECTS)
