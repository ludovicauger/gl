ARCH?=cca.gnu


F90=ftn -g -m64 -fopenmp
CC=cc
CPPFLAGS=-cpp -DUSE_GL
F90FLAGS=-g -m64 -fopenmp -fdefault-real-8 -fopenmp


AR=ar
AREXTR=-x

PREFIX=-Wl,--start-group
SUFFIX=-Wl,--end-group

# Netcdf
NCINC=-I/opt/cray/netcdf/4.3.0/GNU/48/include
NCLIB=-L/opt/cray/netcdf/4.3.0/GNU/48/lib/ -lnetcdf -lnetcdff

# SURFEX libraries
ifeq "$(strip $(MAKEUP))" "yes"
  BINUTILDIR=$(HM_LIB)/util/binutils/gnu/binutils-2.23.2/bfd
  BINUTILIB=-L$(BINUTILDIR)/bfd -lbfd -L$(BINUTILDIR)/libiberty -liberty -lz -ldl
  SFXINC=-I$(HM_LIB)/src/.modpath/
  SFXLIBS=-L$(HM_LIB)//src/ -lutilgl -lgribex -lifsaux -lsurfex -lmse -letrans -ltrans -larpifs -lbiper -lalgor $(BINUTILIB)
else
  # GMKPACK builds GL separately
  DUSE_GL=-DUSE_GL
  GLINC=-I$(HM_LIB)/util/gl/$(ARCH)/mod
  GLLIBS=$(HM_LIB)/util/gl/$(ARCH)/lib/mod.a $(HM_LIB)/util/gl/$(ARCH)/lib/grb.a $(HM_LIB)/util/gl/$(ARCH)/lib/ala.a $(HM_LIB)/util/gl/$(ARCH)/lib/netcdf.a $(HM_LIB)/util/gl/$(ARCH)/lib/xtr.a
  SFXINCDIR1=$(HOMEPACK)/gmkpack_build/src/local/
  SFXINCDIR2=$(HOMEPACK)/gmkpack_build/src/main/
  SFXINC=-I$(SFXINCDIR1)/surfex/SURFEX -I$(SFXINCDIR2)/surfex/SURFEX -I$(SFXINCDIR1)/.intfb/surfex/ -I$(SFXINCDIR2)/.intfb/surfex/ -I$(SFXINCDIR1)/ifsaux/module -I$(SFXINCDIR2)/ifsaux/module
  SFXLIBS=-L$(HOMEPACK)/gmkpack_build/lib -lsurfex.main -lmse.main -lifsaux.main -letrans.main -ltrans.main -larpifs.main -lbiper.main -lalgor.main 
#/project/hirald/auxlibs/lib/librgb.a
endif
