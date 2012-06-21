IFS	=	bufr_io.a

include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

CP_OPT	=	-Iinclude

#SOURCE	=\
#bufr_close.F bufr_open.F bufr_read.F bufr_rewind.F bufr_write.F
#-- Catering toward newbufrio (CY18R3 -> CY18R4)
#   The newbufrio available hopefully in CY18R5
#   S. Saarinen, 19/1/98

SOURCE	=\
oldbufr_close.F oldbufr_open.F oldbufr_read.F oldbufr_rewind.F oldbufr_write.F

OBJECTS	=	$(SOURCE:.F=.o)

.SUFFIXES:
.SUFFIXES:	.o .F

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) $*.F

OBJLIB	=	libbufr_io.a

# Object library

$(OBJLIB):	$(OBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJECTS)

all:	$(OBJECTS)

clean:
	 \rm -f $(OBJECTS)
