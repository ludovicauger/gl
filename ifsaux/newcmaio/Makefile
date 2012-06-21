#
# A makefile to build 
#
#	1) libnewcmaio.a (the new CMA I/O library that supports auto-packing)
#
# Author: Sami Saarinen, ECMWF, 12/11/1997
#                                8/12/1997 (MRFS detection & preallocation implemented)
#                                7/ 1/1998 (Request for file concatenation added)
#                               12/ 1/1998 (Search for concat-flag of an unopened file)
#                               19/ 1/1998 (cma_info-call moved from cma_open to cma_get_ddrs)
#                                4/11/1998 (CMA floating point check routines added)
#
# Version: 1.0
#
# Dependencies on other libs: <Only when linking the target application>
#
#	- libioassign.a 
#	- libpcma.a     
#	- C-libraries
#	- f90-libraries	
#	- -lvfl           (on FUJITSU for preallocations)
#
# Header file dependencies:
#
#	- $(IOASSIGN_DIR)/iostuff.h
#	- $(IOASSIGN_DIR)/ioassign.h
#	- $(PCMA_DIR)/pcma_extern.h
#

.SUFFIXES: .F

IOASSIGN_DIR=../ioassign
PCMA_DIR=../pcma
CCINCL	=	-I$(IOASSIGN_DIR) -I$(PCMA_DIR)

include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

INCLUDE_FILES=	\
		cmaio.h \
		cma_read.h \
		cma_write.h \
		$(IOASSIGN_DIR)/iostuff.h \
		$(IOASSIGN_DIR)/ioassign.h \
		$(PCMA_DIR)/pcma_extern.h 

#
# Only the following SOURCE-files will be brought into the library
# others like cmaflpchecker.F are for use by
# some miscellaneous utilities only
#

SRCF	=	\
		cma_prt_stat.F \
		cma_flperr.F

SRCC	=	 \
		cma_close.c \
		cma_open.c \
		cma_info.c \
		cma_debug.c \
		cma_attach.c \
		cma_detach.c \
		cma_stat.c \
		cma_get_report.c \
		cma_get_ddrs.c \
		cma_wrapup.c \
		cma_read.c \
		cma_readi.c \
		cma_readb.c \
		cma_write.c \
		cma_writei.c \
		cma_writeb.c \
		cma_rewind.c \
		cma_bin_info.c \
		cma_is_packed.c \
		cma_filesize.c \
		cma_bin_file.c \
		cma_on_mrfs.c \
		cma_get_concat.c \
		cma_get_concat_byname.c \
		cma_flpcheck.c

OBJS=$(SRCF:.F=.o) $(SRCC:.c=.o)

OBJLIB=libnewcmaio.a

# Object library

$(OBJLIB): $(OBJS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(OBJS)

# Rules

.c.o:
	$(CC) $(CCFLAGS) $(CCINCL) $(CP_OPT) $<

.F.o:
	$(FC) $(FFLAGS) $(CCINCL) $<

# Dependencies

cma_prt_stat.o: cma_prt_stat.F
cma_flperr.o: cma_flperr.F
cma_close.o:	cma_close.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_open.o:	cma_open.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_info.o:	cma_info.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_debug.o:	cma_debug.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_stat.o:	cma_stat.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_get_report.o: cma_get_report.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_get_ddrs.o: cma_get_ddrs.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_attach.o:	cma_attach.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_detach.o:	cma_detach.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_wrapup.o:	cma_wrapup.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_read.o:	cma_read.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h cma_read.h
cma_readi.o:	cma_readi.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h cma_read.h
cma_readb.o:	cma_readb.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h cma_read.h
cma_write.o:	cma_write.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h cma_write.h
cma_writei.o:	cma_writei.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h cma_write.h
cma_writeb.o:	cma_writeb.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h cma_write.h
cma_rewind.o:	cma_rewind.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_bin_info.o: cma_bin_info.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_bin_file.o: cma_bin_file.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_is_packed.o:cma_is_packed.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_filesize.o: cma_filesize.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_on_mrfs.o: cma_on_mrfs.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_get_concat.o: cma_get_concat.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_get_concat_byname.o: cma_get_concat_byname.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h
cma_flpcheck.o: cma_flpcheck.c $(IOASSIGN_DIR)/iostuff.h cmaio.h $(PCMA_DIR)/pcma_extern.h

clean:
	-rm -f *.o
	-rm -f *.a
