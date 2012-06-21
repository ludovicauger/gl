include ../build/config.$(ARCH)
include ../build/options.$(ARCH)

FSOURCE	=\
balanc.F balbak.F cdiv.F clock.F cptime.F elmhes.F \
eltran.F fft991.F fft992.F gather.F hqr.F hqr2.F ilsum.F isrcheq.F \
isrchfge.F isrchfgt.F isrchfle.F isrchflt.F isrchile.F \
minv.F mxva.F qpassm.F \
rg.F rpassm.F rdot.F qpassf.F rpassf.F \
set99.F  sgemmx.F sgtsl.F \
rsum.F timef.F

CSOURCE	=\
getpidinfo.c ifssig.c

FOBJECTS	=	$(FSOURCE:.F=.o)
COBJECTS	=	$(CSOURCE:.c=.o)


.SUFFIXES:
.SUFFIXES:	.o .F .c

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) -I../include $*.F

OBJLIB	=	libsupport.a

# Object library

$(OBJLIB):	$(FOBJECTS) $(COBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(FOBJECTS) $(COBJECTS)

all:	$(FOBJECTS) $(COBJECTS)

clean:
	 \rm -f $(FOBJECTS)
