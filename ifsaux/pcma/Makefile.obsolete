#
# A makefile to build 
#
#	1) libpcma.a (CMA-packer library)
#
# Author: Sami Saarinen, ECMWF, 12/11/1997 (version 3.5)
#            - " -               8/12/1997 (version 4.0)
#            - " -              18/ 1/1998 (version 4.1)
#            - " -              19/ 1/1998 (version 4.2)
#            - " -              12/ 2/1998 (version 4.3)
#            - " -              16/ 8/1998 (version 4.4)
#
# Version: 3.5
#          4.0 : Supports FUJITSU preallocation for output files
#          4.1 : Use of fmod()-function in pcma_5 & pcma_6
#          4.2 : Packed buffer zeroing in pcma_alloc() for safety reasons
#                Reference to IOASSIGN (IOprealloc()) removed
#                Use of fmod()-function in pcma_4, too.
#          4.3 : upcma2cma_() renamed to upcmaTOcma()
#                New interface to upcma2cma_() created
#          4.4 : Packing method#9 for replicated values
#                introduced in pcma_9.c
#
# Dependencies on other libs: 
#
#       - -lvfl (for prealloc on FUJITSU)
#       - -lm on many workstation systems to get access to fmod()
#

include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

INCLUDE_FILES=pcma.h pcma_extern.h lzw.h

SRCC	=	 \
		util.c \
		pcma.c \
		pcma_1.c \
		pcma_2.c \
		pcma_3.c \
		pcma_4.c \
		pcma_5.c \
		pcma_6.c \
		pcma_7.c \
		pcma_8.c \
		pcma_9.c \
		upcma.c

OBJS=$(SRCC:.c=.o)

OBJLIB=libpcma.a

# Object library

$(OBJLIB): $(OBJS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJS)

# Rules

.c.o:
	$(CC) -c $(CCFLAGS) $(CP_OPT) $<

# Dependencies

util.o:		util.c pcma.h pcma_extern.h
pcma.o:		pcma.c pcma.h pcma_extern.h
pcma_1.o:	pcma_1.c pcma.h pcma_extern.h
pcma_2.o:	pcma_2.c pcma.h pcma_extern.h
pcma_3.o:	pcma_3.c lzw.h pcma.h pcma_extern.h
pcma_4.o:	pcma_4.c pcma.h pcma_extern.h
pcma_5.o:	pcma_5.c pcma.h pcma_extern.h
pcma_6.o:	pcma_6.c pcma.h pcma_extern.h
pcma_7.o:	pcma_7.c pcma.h pcma_extern.h
pcma_8.o:	pcma_8.c pcma.h pcma_extern.h
pcma_9.o:	pcma_9.c pcma.h pcma_extern.h
upcma.o:	upcma.c pcma.h pcma_extern.h

clean:
	-rm -f *.o
	-rm -f *.a
