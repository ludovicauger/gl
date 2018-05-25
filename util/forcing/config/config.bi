ARCH?=bifrost


F90=ifort -Nmpi -Nmkl
CC=gcc
CPPFLAGS=-DUSE_GL

F90FLAGS = -g -traceback -Nverbose -Nmpi -noauto -openmp -openmp-threadprivate=compat -O3 -align all -fp-model precise -fp-speculation=safe -convert big_endian -assume byterecl -ftz -fpe0 -free -r8 

AR=ar
AREXTR=-x

PREFIX=-Wl,--start-group
SUFFIX=-Wl,--end-group

# Netcdf
NCINC=-I$(NETCDF_DIR)/include/
NCLIB=-L$(NETCDF_DIR)/lib/ -lnetcdf -lnetcdff -Wl,-rpath=$(NETCDF_DIR)/lib

# SURFEX libraries
ifeq "$(strip $(MAKEUP))" "yes"
  SFXINC=-I$(HM_LIB)/src/.modpath/
  SFXLIBS=-L$(HM_LIB)/src/ -lutilgl -lgribex -lifsaux -lsurfex -lmse -letrans -ltrans -larpifs -lbiper -lalgor
else
  # GMKPACK builds GL separately
  DUSE_GL=-DUSE_GL
  GLINC=-I$(HM_LIB)/util/gl/$(ARCH)/mod
  GLLIBS=$(HM_LIB)/util/gl/$(ARCH)/lib/mod.a $(HM_LIB)/util/gl/$(ARCH)/lib/grb.a $(HM_LIB)/util/gl/$(ARCH)/lib/ala.a $(HM_LIB)/util/gl/$(ARCH)/lib/netcdf.a $(HM_LIB)/util/gl/$(ARCH)/lib/xtr.a
  SFXINCDIR1=$(HM_DATA)/gmkpack_build/src/local/
  SFXINCDIR2=$(HM_DATA)/gmkpack_build/src/main/
  SFXINC=-I$(SFXINCDIR1)/surfex/SURFEX -I$(SFXINCDIR2)/surfex/SURFEX -I$(SFXINCDIR1)/.intfb/surfex/ -I$(SFXINCDIR2)/.intfb/surfex/ -I$(SFXINCDIR1)/ifsaux/module -I$(SFXINCDIR2)/ifsaux/module
  SFXLIBS=-L$(HM_DATA)/gmkpack_build/lib -lsurfex.main -lmse.main -lifsaux.main -letrans.main -ltrans.main -larpifs.main -lbiper.main -lalgor.main -L$(AUXLIBS) -lgribex
endif

#/project/hirald/auxlibs/lib/librgb.a
