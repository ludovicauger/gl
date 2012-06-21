#
# A makefile to build 
#
#	1) libnewbufrio.a (the new BUFR I/O library with file attributes handling)
#
# Author: Sami Saarinen, ECMWF,  8/12/1997
#
# Version: 1.0
#
# Dependencies on other libs: <Only when linking the target application>
#
#	- libioassign.a
#	- C-libraries
#	- f90-libraries	
#	- -lvfl           (on FUJITSU for preallocations)
#
# Header file dependencies:
#
#	- $(IOASSIGN_DIR)/iostuff.h
#	- $(IOASSIGN_DIR)/ioassign.h
#

.SUFFIXES: .F

IOASSIGN_DIR=../ioassign

include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

INCLUDE_FILES=	\
		bufrio.h \
		$(IOASSIGN_DIR)/iostuff.h \
		$(IOASSIGN_DIR)/ioassign.h \

SRCF	=	\
		bufr_prt_stat.F

SRCC	=	 \
		bufr_info.c \
		bufr_debug.c \
		bufr_attach.c \
		bufr_detach.c \
		bufr_stat.c \
		bufr_get_msg.c \
		bufr_wrapup.c \
		bufr_read.c \
		bufr_write.c \
		bufr_rewind.c \
		bufr_bin_info.c \
		bufr_msg_info.c \
		bufr_filesize.c \
		bufr_bin_file.c \
		bufr_special.c \
		bufr_open.c \
		bufr_close.c \
		bufr_on_mrfs.c

OBJS=$(SRCF:.F=.o) $(SRCC:.c=.o)

OBJLIB=libnewbufrio.a

# Object library

$(OBJLIB): $(OBJS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJS)

# Rules

.c.o:
	$(CC) $(CCFLAGS) -I$(IOASSIGN_DIR) $<

.F.o:
	$(FC) $(FCFLAGS) $<

# Dependencies

bufr_close.o:	bufr_close.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_open.o:	bufr_open.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_info.o:	bufr_info.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_msg_info.o:bufr_msg_info.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_debug.o:	bufr_debug.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_stat.o:	bufr_stat.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_get_msg.o: bufr_get_msg.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_attach.o:	bufr_attach.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_detach.o:	bufr_detach.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_prt_stat.o: bufr_prt_stat.F
bufr_wrapup.o:	bufr_wrapup.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_read.o:	bufr_read.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_write.o:	bufr_write.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_rewind.o:	bufr_rewind.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_bin_info.o: bufr_bin_info.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_bin_file.o: bufr_bin_file.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_filesize.o: bufr_filesize.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_special.o: bufr_special.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
bufr_on_mrfs.o: bufr_on_mrfs.c $(IOASSIGN_DIR)/iostuff.h bufrio.h
