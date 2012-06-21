#
# A makefile to build MRFSTOOLS executables
#
#	1) mrfs2disk : copies file from PEs' MRFS to a disk with
#                      possible concatenation
#       2) disk2mrfs : copies file from disk to PEs' MRFS with
#                      possible scattering of the concatenated data
#
#       3) mr2d_create: Creates MR2D concatenated file into the disk.
#
#       4) mr2d_split: Splits MR2D concatenated file into several files.
#
# Executables (1) and (2) are designed to run in a parallel-mode
#
# Programs (3) and (4) work only for non-distributed files
#
#
# Author: Sami Saarinen, ECMWF,  7/ 1/1998
#
# Version: 1.0
#
# Dependencies on other libs: <Only when linking the target application>
#
#	- C-libraries
#	- f90-libraries	
#	- -lvfl           (on FUJITSU for preallocations)
#  ... and except mr2d_create or mr2d_split
#	- -lmpe3 -lmpx2   (on FUJITSU; message passing)
#	- -lcvp           (on FUJITSU)
#
# Header file dependencies:
#
#	- hdr.h
#	- mr2d_hdr.h
#

.SUFFIXES: .F

include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

INCLUDE_FILES=	\
		hdr.h \
		mr2d_hdr.h

SRCF	=	 \
		mrfscopy.F

SRCC	=	\
		disk2mrfs.c \
		filesize.c \
		kmg.c \
		mrfs2disk.c \
		prealloc.c \
		pseudo_main.c \
		mrfsio.c \
		mr2d_create.c \
		mr2d_split.c

OBJS=$(SRCF:.F=.o) $(SRCC:.c=.o)

OBJLIB=libmrfstools.a

# Executable

all:	mrfs2disk disk2mrfs mr2d_create mr2d_split

mrfs2disk:	$(OBJLIB)
	-@ar dv $(OBJLIB) mrfscopy.o mr2d_create.o mr2d_split.o
	$(LD) -o $@ $(LDFLAGS) mrfscopy.o $(OBJLIB) $(LIBS)

disk2mrfs:	mrfs2disk
	ln -s mrfs2disk $@

mr2d_create:	mr2d_create.o $(OBJLIB)
	$(LDCC) $(LDCCFLAGS) -o $@ mr2d_create.o $(OBJLIB) $(CCLIBS)

mr2d_split:	mr2d_split.o $(OBJLIB)
	$(LDCC) $(LDCCFLAGS) -o $@ mr2d_split.o $(OBJLIB) $(CCLIBS)

# Object library

$(OBJLIB): $(OBJS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJS)

# Rules

.c.o:
	$(CC) $(CCFLAGS) $<

.F.o:
	$(FC) $(FCFLAGS) $<

# Dependencies

mrfscopy.o:	mrfscopy.F

pseudo_main.o:	pseudo_main.c hdr.h
mrfs2disk.o:	mrfs2disk.c hdr.h
filesize.o:	filesize.c hdr.h
prealloc.o:	prealloc.c hdr.h
kmg.o:		kmg.c hdr.h
disk2mrfs.o:	disk2mrfs.c hdr.h
mrfsio.o:	mrfsio.c hdr.h

mr2d_create.o:	mr2d_create.c mr2d_hdr.h
mr2d_split.o:	mr2d_split.c mr2d_hdr.h
