include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

CP_OPT = -Iinclude

FSOURCE	=\
ctcab.F ctonb.F dd.F dds.F ecube.F euclide.F m1qn3.F m1qn3a.F mlis0.F

OBJECTS	=	$(FSOURCE:.F=.o)

.SUFFIXES:
.SUFFIXES:	.o .F .c

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) $*.F

OBJLIB	=	libminim.a

# Object library

$(OBJLIB):	$(OBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJECTS)

all:	$(OBJECTS)

clean:
	 \rm -f $(OBJECTS)
