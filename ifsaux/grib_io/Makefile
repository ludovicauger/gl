include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

CP_OPT	=	-Iinclude

#
# Only the following SOURCE-files will be brought into the library
# others like gribtrace/gribdiff.F are for use by
# some miscellaneous utilities only
#

SOURCE	=\
grib_close.F grib_open.F grib_read.F grib_rewind.F grib_write.F grib_info.F \
grib_set.F

OBJECTS	=	$(SOURCE:.F=.o)

.SUFFIXES:
.SUFFIXES:	.o .F

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) $*.F

OBJLIB	= libgrib_io.a

# Object library

$(OBJLIB):	$(OBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJECTS)	

all:	$(OBJECTS)

clean:
	 \rm -f $(OBJECTS)
