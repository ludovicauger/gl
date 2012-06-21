include ../build/config.fixed.$(ARCH)
include ../build/options.$(ARCH)

FSOURCE	=\
angles.F datx.F dsort2.F gcr.F i2x.F landr.F lanso.F loadev.F machar.F \
mortho.F ortbnd.F prangl.F prrule.F purge.F pythag.F random.F ritvec.F \
startv.F stpone.F tql2.F tqlb.F

OBJECTS	=	$(FSOURCE:.F=.o)


.SUFFIXES:
.SUFFIXES:	.o .F .c

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) $*.F

OBJLIB	=	liblanczos.a

$(OBJLIB):	$(OBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJECTS)

all:	$(OBJECTS)

clean:
	 \rm -f $(OBJECTS)
