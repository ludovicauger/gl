#

include ../config/config.$(ARCH)

INC=-I$(PWD)/../.intfb $(NCINC)
LIBS=$(PREFIX) $(NCLIB)
ifeq ($(DUSE_FIMEX),-DUSE_FIMEX)
  INC   += $(FIMEXINC)
  LIBS  += $(FIMEXLIBS)
endif
INC   += $(SFXINC)
LIBS  += $(SFXLIBS)
ifeq ($(DUSE_GL),-DUSE_GL)
  INC   += $(GLINC)
  LIBS  += $(GLLIBS)
endif
LIBS  += $(SUFFIX)

FORC_OBJS=my_forc_alp_for_0203.o \
          my_forc_alqueva0206.o \
          my_forc_cdp9697.o \
          my_forc_figl.o \
          my_forc_hapex.o \
          my_forcing.o \
          my_forc_ma01.o \
          my_forc_me93.o \
          my_forc_plm.o \
          my_forc_safran.o \
          my_forc_vl92.o \
          open_close_bin_asc_forc.o \
          write_netcdf.o \
          pre_input_experiment.o

LIB_FORC=libforc.a

%.o:%.F90
	$(F90) $(INC) -c $(CPPFLAGS) $(F90FLAGS) $<    

%.o:%.f90
	$(F90) $(INC) -c $(F90FLAGS) $< 

all: $(LIB_FORC)

$(LIB_FORC) :  $(FORC_OBJS)
	find . -follow -name '*.o'| xargs $(AR) r $(LIB_FORC)

clean:
	rm -f *.o
	rm -f *.mod
	rm -f libforc.a
