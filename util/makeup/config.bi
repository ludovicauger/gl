# File: config.bi
#

MOD=mod

FOPT= -noauto -qopenmp -qopenmp-threadprivate=compat -O3 -align all \
     -fp-model precise -fp-speculation=safe -convert big_endian -assume byterecl -ftz -fpe0
COPT=-O2 -fp-model precise -Nmpi -Nmkl

FDEFS=-DLINUX -DLITTLE -DLITTLE_ENDIAN -DHIGHRES -DADDRESS64 -DPOINTER_64 -D_ABI64 -DBLAS -DSTATIC_LINKING -DINTEL -DINTEGER_IS_INT \
      -DREAL_8 -DREAL_BIGGER_THAN_INTEGER -D_RTTOV_DO_DISTRIBCOEF -DNO_CURSES -DGRIB_API_1 -DINTEL_BUG_MPOBSEQ -DUSE_HDF5 -DOLDBUFR \
      -Din_surfex -DSFX_ARO -DSFX_ASC -DSFX_OL -DSFX_TXT -DSFX_FA=sfx_fa -DSFX_LFI -DUSE_SODA -DODB_MONITOR
CDEFS=-DLINUX -DLITTLE -DLITTLE_ENDIAN -DHIGHRES -DADDRESS64 -DPOINTER_64 -D_ABI64 -DBLAS \
      -DSTATIC_LINKING -DINTEL -DINTEGER_IS_INT -DREAL_8 -DREAL_BIGGER_THAN_INTEGER \
      -D_RTTOV_DO_DISTRIBCOEF -DNO_CURSES

CC=icc -g -traceback -Nmpi
CCFLAGS=$(COPT) $(CDEFS) -Dlinux -DFOPEN64 

FC=ifort -g -traceback -Nverbose -Nmpi
FCFLAGS=$(FOPT) $(FDEFS)

FCFREE=-free
FCFIXED=-nofree
AUTODBL=-r8
AUTODBLSFX=$(AUTODBL)
NETCDF_INC=-I$(NETCDF_DIR)/include/
NETCDF_LIB=$(NETCDF_DIR)/lib/libnetcdf.a $(NETCDF_DIR)/lib/libnetcdff.a $(NETCDF_DIR)/lib/libnetcdf.a

HDFINCLUDES := -I$(HDF5_DIR)/include
HDFLIBS     := $(HDF5_DIR)/lib/libhdf5_fortran.a $(HDF5_DIR)/lib/libhdf5.a $(HDF5_DIR)/lib/libhdf5_fortran.a -L/usr/lib64 -lz

# SQLITE3
ifneq (,$(findstring obstat,$(OBSMONITOR)))
FDEFS += -DODB_MONITOR
SQLITE_LIB := -L$(ROOT)/../util/sqlite3/flibs/ -lfsqlite \
              /home/harmonie/auxlibs/sqlite3_trunk/lib/libsqlite3.a \
              -Wl,-rpath=/home/harmonie/auxlibs/sqlite3_trunk/lib/

SQLITE_INC := -I$(ROOT)/../util/sqlite3/flibs/
endif

BINSQLITE3=/home/harmonie/auxlibs/sqlite3_trunk/bin/sqlite3
BUILD_SQLITE3 = no


LD=ifort -O3 -g -traceback -qopenmp -qopenmp-threadprivate compat -fpe0 -ftz -fp-model precise -Nmpi
LDFLAGS=-pc 64 -qopenmp

# System-dependent libraries - ALWAYS LOADED - (absolute filename or short name) :
LD_SYS01 = -lpthread

# INTEL Math Kernel Library
# Lapack:
LD_LANG01 = -Nmkl -lmkl_lapack95_lp64
# Blas:
LD_LANG02 = -lmkl_intel_lp64 -lmkl_sequential -lmkl_core \
            -limf -lm

# MPI:
LD_MPI01 = -Nmpi -lmpi

SYSLIBS= $(LD_SYS01) \
         $(LD_LANG01) $(LD_LANG02) $(LD_MPI01) \
         $(ECCODES_LIB) \
         $(NETCDF_LIB) $(HDFLIBS) \
         $(SQLITE_LIB)

INCLDIRS=$(ECCODES_INCLUDE) $(NETCDF_INC) $(HDFINCLUDES) $(SQLITE_INC)

RANLIB=ls -l

PRESEARCH=-Wl,--start-group
POSTSEARCH=-Wl,--end-group

MPIDIR=/usr

YACCLEX_LIBS=-lm

LDCC=icc -O2 -DLINUX  -w -lifcore -lifport -Nmpi -lmpi

NPES=16

SFX_FCFLAGS=-DARO=aro -DOL=ol -DASC=asc -DTXT=txt -DFA=fa -DLFI=lfi

AUXSOURCES=sources.linux

# comma-separated list of external module references 
EXTMODS=netcdf,hdf5,ifcore,ifport,sqlite,grib_api,iso_c_binding,odb_c_binding

ifeq ($(PROJ),utiloulan)
FCFLAGS := $(subst -DLITTLE_ENDIAN,,$(FCFLAGS))
endif

ifeq ($(PROJ),gribex)
AUTODBL := $(subst -r8,-r8 -i4,$(AUTODBL))
endif
ifeq ($(PROJ),bufr)
AUTODBL := $(subst -r8,-r8 -i4,$(AUTODBL))
endif
ifeq ($(PROJ),rgb)
AUTODBL := $(subst -r8,-r8 -i4,$(AUTODBL))
endif

#ifeq ($(PROJ),arp)
#mpobseq_pack.o: FCFLAGS := $(subst -O3,-O0,$(FCFLAGS))
#mpobseqtl_pack.o: FCFLAGS := $(subst -O3,-O0,$(FCFLAGS))
#mpobseqad_unpck.o: FCFLAGS := $(subst -O3,-O0,$(FCFLAGS))
#endif

# Lower optimisation to avoid compiler crash
mode_read_surf_lfi.o:  FCFLAGS := $(subst -O3,-O0,$(FCFLAGS))
write_surfx1_aro.o:  FCFLAGS := $(subst -O3,-O0,$(FCFLAGS))
##rrtm_rtrn1a_140gp.o:  FCFLAGS := $(subst -O3,-O0 -check bounds,$(FCFLAGS))
rrtm_rtrn1a_140gp.o:  FCFLAGS := $(subst -O3,-O0,$(FCFLAGS))

# Remove check on INTENT 
m7_coaset.o:  FCFLAGS := $(subst -warn errors,,$(FCFLAGS))
m7_dgas.o:  FCFLAGS := $(subst -warn errors,,$(FCFLAGS))

# Remove check on compiler directives
prism_dummy_mod.o:  FCFLAGS := $(subst -warn errors,,$(FCFLAGS))

# Remove check on pointers
#gp_model.o: FCFLAGS := $(subst -check all,-check all -check nopointers,$(FCFLAGS))
#ecoupl1.o: FCFLAGS := $(subst -check all,-check all -check nopointers,$(FCFLAGS))

# Remove check on pointers and bounds
#cpg_drv.o:     FCFLAGS := $(subst -check all, -check all -check nobounds -check nopointers,$(FCFLAGS))
#prefpbipos.o:  FCFLAGS := $(subst -check all, -check all -check nobounds -check nopointers,$(FCFLAGS))
#posfpbipos.o:  FCFLAGS := $(subst -check all, -check all -check nobounds -check nopointers,$(FCFLAGS))

#
# Remove check bounds
# The list needs to be checked again for cy40
#
call_sl.o: FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
call_sl_ad.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
call_sl_tl.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg.o:      FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpgad.o:      FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpgtl.o:      FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_dia.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_drv.o:     FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_dyn.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_dyn_ad.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_dyn_tl.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_end.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_end_ad.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_end_tl.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_gp.o:   FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_gp_ad.o: FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg_gp_tl.o: FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg5_gp.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpg5.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
cpglag.o:   FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
esrlxt1.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
elarmes.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
larcinb.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
lattex.o:   FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
lapinea.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
lapinea5.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
lapineaad.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
lapineatl.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
scan2m.o:   FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
stepo.o:   FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
vpos.o:     FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
pos.o:      FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
maxmin.o:   FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
mf_phys.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
mpl_recv_mod.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
mpl_send_mod.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
#rrtm_rtrn1a_140gp.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
shuman_mf.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
extper_mod.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
prefpbipos.o :  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
posfpbipos.o:  FCFLAGS := $(subst -check bounds,-check nobounds,$(FCFLAGS))
