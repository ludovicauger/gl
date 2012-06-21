include ../build/config.fixed.$(ARCH)
include ../build/options.$(ARCH)

FSOURCE	=\
balanc.F balbak.F cdiv.F clock.F cptime.F elmhes.F \
eltran.F fft991.F fft992.F gather.F hqr.F hqr2.F ilsum.F isrcheq.F \
isrchfge.F isrchfgt.F isrchfle.F isrchflt.F isrchile.F \
minv.F mxva.F qpassm.F get_opt.F \
rg.F rpassm.F rdot.F qpassf.F rpassf.F \
set99.F  sgemmx.F sgtsl.F \
rsum.F timef.F
F90SOURCE =user_clock.F90 cmpl_binding.F90 convin.F90 convout.F90 mxmaop.F90 \
gstats.F90 gstats_label.F90 gstats_print.F90 gstats_setup.F90 gstats_psut.F90

CSOURCE	=\
getpidinfo.c ifssig.c mpe_locking.c

FOBJECTS	=	$(FSOURCE:.F=.o)
F90OBJECTS	=	$(F90SOURCE:.F90=.o)
COBJECTS	=	$(CSOURCE:.c=.o)


.SUFFIXES:
.SUFFIXES:	.o .F .c .F90

.F.o :
	$(FC) $(CP_OPT) $(FFLAGS) -I../include $*.F
.F90.o :
	$(FC) $(CP_OPT) $(FFLAGS) -I../include $*.F90

OBJLIB	=	libsupport.a

# Object library

$(OBJLIB):	$(FOBJECTS) $(F90OBJECTS) $(COBJECTS)
	-@rm -f $(OBJLIB)
	ar qv $(OBJLIB) $(FOBJECTS) $(F90OBJECTS) $(COBJECTS)

all:	$(FOBJECTS) $(COBJECTS) $(F90OBJECTS)

clean:
	 \rm -f $(FOBJECTS)
