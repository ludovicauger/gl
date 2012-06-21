
include ../build/config.fixed.$(ARCH)
include ../build/options.$(ARCH)

SOURCE	=	mpesim.F

OBJECTS	=	$(SOURCE:.F=.o)

.SUFFIXES:
.SUFFIXES:	.o .F

.F.o :
	$(FC) $(FFLAGS) $(CP_OPT) -Wp,-DDUMMY $*.F

OBJLIB	=	libmpe.a

# Object library

$(OBJLIB):	$(OBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJECTS)

all:	$(OBJECTS)

clean:
	 \rm -f $(OBJECTS)
