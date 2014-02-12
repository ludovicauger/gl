#
ARCH=linux.gfortran.mpi

include config/config.$(ARCH)

# Installation directory
LOC_BINDIR=bin

INC=-I$(PWD)/.intfb $(NCINC)
LIBS=$(PREFIX) $(NCLIB)
ifeq "$(strip $(DUSE_FIMEX))" "-DUSE_FIMEX"
  INC   += $(FIMEXINC)
  LIBS  += $(FIMEXLIBS)
endif
ifeq "$(strip $(DUSE_GL))" "-DUSE_GL"
  INC   += $(GLINC)
  LIBS  += $(GLLIBS)
endif
INC   += $(SFXINC)
LIBS  += $(SFXLIBS)
LIBS  += $(SUFFIX)

LIB_FORC=FORC/libforc.a

%.o:%.F90
	$(F90) $(INC) -c $(CPPFLAGS) $(F90FLAGS) $<    

%.o:%.f90
	$(F90) $(INC) -c $(F90FLAGS) $< 

all: pre_input_experiment

intfb:
	./create_intfb.sh  || exit 1
	cd .intfb; make -f Makefile ARCH=$(ARCH)

forc:
	cd FORC; make ARCH=$(ARCH);

pre_input_experiment: intfb forc
	$(AR) $(AREXTR) $(LIB_FORC) pre_input_experiment.o
	mkdir -p $(LOC_BINDIR)
	$(F90) -o $(LOC_BINDIR)/PRE_INPUT_EXPERIMENT pre_input_experiment.o $(LIB_FORC) $(F90FLAGS) $(LIBS)

clean:
	[ -d .intfb ] || mkdir .intfb
	cd .intfb; make -f Makefile ARCH=$(ARCH) clean
	cd FORC; make ARCH=$(ARCH) clean
	rm -f *.o
	rm -f *.mod

installharmonie:
	[ -d $(BINDIR) ] || mkdir $(BINDIR)
	cp $(LOC_BINDIR)/PRE_INPUT_EXPERIMENT $(BINDIR)/PRE_INPUT_EXPERIMENT
