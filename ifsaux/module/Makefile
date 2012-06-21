include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

SOURCE	=\
distio.F ecsort.F strhandler.F yom_distributed_vectors.F

OBJECTS	=	$(SOURCE:.F=.o)

.SUFFIXES:
.SUFFIXES:	.o .F

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) $*.F

OBJLIB	=	libmodule.a

# Object library

$(OBJLIB):	$(OBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJECTS)

all:	$(OBJECTS)

clean:
	 \rm -f $(OBJECTS)
# DO NOT DELETE THIS LINE - used by make depend
ecsort.o: strhandler.mod
distio.mod: ./distio.o
ecsort.mod: ./ecsort.o
procedure.mod: ./yom_distributed_vectors.o
strhandler.mod: ./strhandler.o
yom_distributed_vectors.mod: ./yom_distributed_vectors.o
