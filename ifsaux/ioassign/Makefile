#
# A makefile to build 
#
#	libioassign.a (I/O-assign library)
#
# Author: Sami Saarinen, ECMWF, 12/11/1997
#                                8/12/1997 (version 1.5)
#                               12/ 1/1998 (version 1.6)
#                               21/ 1/1998 (version 1.7)
#                                4/11/1998 (version 1.9)
#
# Version: 1.3
#          1.5 : Support for FUJITSU preallocation
#          1.6 : -k flag added to detect file concatenation
#          1.7 : Negative number accepted for -k's argument
#          1.9 : Resolves filenames containing environment variables
#                Automatic mkdir if requested
#
# Dependencies on other libs: NONE (except C-libraries)
#

include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

INCLUDE_FILES=iostuff.h ioassign.h

SRCC	=	 \
		iostuff_init.c \
		iogetattr.c \
		ioassign_write.c \
		ioassign_read.c \
		iogetsize.c \
		iotimes.c \
		iostrdup.c \
		iocopy.c \
		ioknowncmd.c \
		iosetbuf.c \
		ioprealloc.c \
		ioconcat.c

OBJS=$(SRCC:.c=.o)

OBJLIB=libioassign.a

# Object library

$(OBJLIB): $(OBJS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJS)

# Rules

.c.o:
	$(CC) -c $(CCFLAGS) $(CP_OPT) $<

# Dependencies

iostuff_init.o:	iogetsize.c iostuff.h
iogetattr.o:	iogetattr.c iostuff.h ioassign.h
iogetsize.o:	iogetsize.c iostuff.h
iotimes.o:	iotimes.c iostuff.h
iostrdup.o:	iostrdup.c iostuff.h
iocopy.o:	iocopy.c iostuff.h
ioknowncmd.o:	ioknowncmd.c iostuff.h
iosetbuf.o:	iosetbuf.c iostuff.h
ioassign.o:		ioassign.c iostuff.h ioassign.h
ioassign_read.o:	ioassign_read.c iostuff.h ioassign.h
ioassign_write.o:	ioassign_write.c iostuff.h ioassign.h
ioprealloc.o:	ioprealloc.c iostuff.h
ioconcat.o:	ioconcat.c iostuff.h

clean:
	-rm -f *.o
	-rm -f *.a
