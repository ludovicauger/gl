include ../build/config.fixed.$(ARCH)
include ../build/options.$(ARCH)

FSOURCE	=\
ctor.F itor.F iusrcl.F \
rtoc.F rtoi.F \
expand21.F pack21.F

CSOURCE	=\
gethwm.c  \
rsort32.c addrdiff.c

FOBJECTS	=	$(FSOURCE:.F=.o)
COBJECTS	=	$(CSOURCE:.c=.o)


.SUFFIXES:
.SUFFIXES:	.o .F .c

.c.o :
	$(CC) $(CCFLAGS) $(CP_OPT) $<

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) $<

OBJLIB	=	libutilities.a

# Object library

$(OBJLIB):	$(FOBJECTS) $(COBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(FOBJECTS) $(COBJECTS)

all:	$(FOBJECTS) $(COBJECTS)

clean:
	 \rm -f $(FOBJECTS)
	 \rm -f $(COBJECTS)
