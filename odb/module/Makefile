#
# Makefile to build ODB modules
#

FCEXT	=F90

include $(ROOT)/build/config.$(ARCH)

OBJS=	parnice1.o \
	parnice2.o \
	str.o \
	odbsort.o \
	iodist.o \
	odbmp.o \
	odbshared.o \
	odb.o \
	odbutil.o \
	context.o \
	stackdb.o

PAROBJS=	\
	parkind1.o \
	parkind2.o \
	pardimo.o \
	parcma.o \
	parnumc.o \
	parbufr.o

AUXOBJS=\
	yomdb.o \
	yomdbaux.o \
	yomcoctp.o \
	yomct0.o \
	yomvar.o \
	yomlun.o \
	yomobset.o \
	yomcmddr.o \
	yomcmhdr.o \
	yomcmbdy.o \
	yomoba.o \
	yomvnmb.o \
	yomcma.o \
	yomdimo.o \
	yomcosjo.o \
	yomnumc.o \
	yomglp.o \
	comkey.o \
	comsec1.o \
	comsup.o \
	combufr.o

AUXSRC=$(PAROBJS:.o=.F90) $(AUXOBJS:.o=.F90)

.SUFFIXES: .F90 .o

# no = do not use external module dir (the default)
no:	f90_links $(AUXOBJS) $(OBJS)

# yes = do use external module dir
yes:	f90_mods $(OBJS)

.F90.o:
	$(FC) -c $(FCINCL) $(FCFLAGS) $*.$(FCEXT)

$(AUXOBJS):	$(PAROBJS)

f90_mods:
#	-ln -s $(EXTMODULES_DIR)/ifsaux/*.mod  . 2>/dev/null
#	-ln -s $(EXTMODULES_DIR)/ifs/*.mod     . 2>/dev/null
	-ln -s $(EXTMODULES_DIR)/obsproc/*.mod . 2>/dev/null

f90_links:	foobar
	-rm -f $(AUXSRC)
	ln -s $(ROOT)/../ifsaux/module/parkind1.F90 .
	ln -s $(ROOT)/../ifsaux/module/parkind2.F90 .
	ln -s $(ROOT)/../ifs/module/pardimo.F90 .
	ln -s $(ROOT)/../ifs/module/parcma.F90 .
	ln -s $(ROOT)/../obsproc/module/parnumc.F90 .
	ln -s $(ROOT)/../obsproc/module/parbufr.F90 .
	ln -s $(ROOT)/../ifs/module/yomdb.F90 .
	ln -s $(ROOT)/../ifs/module/yomdbaux.F90 .
	ln -s $(ROOT)/../ifs/module/yomcoctp.F90 .
	ln -s $(ROOT)/../ifs/module/yomct0.F90 .
	ln -s $(ROOT)/../ifs/module/yomvar.F90 .
	ln -s $(ROOT)/../ifs/module/yomlun.F90 .
	ln -s $(ROOT)/../ifs/module/yomobset.F90 .
	ln -s $(ROOT)/../ifs/module/yomcmddr.F90 .
	ln -s $(ROOT)/../ifs/module/yomcmhdr.F90 .
	ln -s $(ROOT)/../ifs/module/yomcmbdy.F90 .
	ln -s $(ROOT)/../ifs/module/yomoba.F90 .
	ln -s $(ROOT)/../ifs/module/yomvnmb.F90 .
	ln -s $(ROOT)/../ifs/module/yomcma.F90 .
	ln -s $(ROOT)/../ifs/module/yomdimo.F90 .
	ln -s $(ROOT)/../ifs/module/yomcosjo.F90 .
	ln -s $(ROOT)/../obsproc/module/yomnumc.F90 .
	ln -s $(ROOT)/../obsproc/module/yomglp.F90 .
	ln -s $(ROOT)/../obsproc/module/comkey.F90 .
	ln -s $(ROOT)/../obsproc/module/comsec1.F90 .
	ln -s $(ROOT)/../obsproc/module/comsup.F90 .
	ln -s $(ROOT)/../obsproc/module/combufr.F90 .

parkind1.o: parkind1.F90
parkind2.o: parkind2.F90
pardimo.o: pardimo.F90
parcma.o: parcma.F90
parnumc.o: parnumc.F90
parbufr.o: parbufr.F90

yomdb.o: yomdb.F90
yomdbaux.o: yomdbaux.F90
yomcoctp.o: yomcoctp.F90
yomct0.o: yomct0.F90
yomvar.o: yomvar.F90
yomlun.o: yomlun.F90
yomobset.o: yomobset.F90
yomcmddr.o: yomcmddr.F90
yomcmhdr.o: yomcmhdr.F90
yomcmbdy.o: yomcmbdy.F90
yomoba.o: yomoba.F90
yomvnmb.o: yomvnmb.F90
yomcma.o: yomcma.F90
yomdimo.o: yomdimo.F90
yomcosjo.o: yomcosjo.F90

yomnumc.o: yomnumc.F90
yomglp.o: yomglp.F90
comkey.o: comkey.F90
comsec1.o: comsec1.F90
comsup.o: comsup.F90
combufr.o: combufr.F90

# The following are genuinely part of the ODB

parnice1.o:	parnice1.F90
parnice2.o:	parnice2.F90
str.o:		str.F90 $(INCL)/tsmbnice.h parnice1.o
odbsort.o:	odbsort.F90 str.o $(INCL)/tsmbnice.h parnice1.o
iodist.o:	iodist.F90 $(INCL)/tsmbnice.h parnice1.o
odbmp.o:	odbmp.F90 $(INCL)/fodbmp.h str.o $(INCL)/tsmbnice.h parnice1.o
odbshared.o:	odbshared.F90 odbmp.o str.o $(INCL)/tsmbnice.h parnice1.o
odbutil.o:	odbutil.F90 $(INCL)/fodbutil.h odbmp.o odbshared.o \
		odbsort.o str.o $(INCL)/tsmbnice.h parnice1.o
odb.o:		odb.F90 $(INCL)/fodb.h odbmp.o odbshared.o odbutil.o \
		odbsort.o str.o $(INCL)/tsmbnice.h parnice1.o
context.o:	context.F90 odbshared.o $(INCL)/tsmbnice.h parnice1.o
stackdb.o:	stackdb.F90 odbshared.o $(INCL)/tsmbnice.h parnice1.o

foobar:

clean:
	-rm -f $(AUXSRC)
	-rm -f *.o
	-rm -f *.lst
	-rm -f *.mod
	-rm -f *~
