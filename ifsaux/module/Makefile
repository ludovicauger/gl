include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

SOURCE	=\
parkind1.F90 parkind2.F90 distio.F90 ecsort.F90 strhandler.F90 yom_distributed_vectors.F90

OBJECTS	=	$(SOURCE:.F90=.o)

.SUFFIXES:
.SUFFIXES:	.o .F90

.F90.o :
	$(FC) $(CP_OPT) $(FFLAGS) -I../include $*.F90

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
