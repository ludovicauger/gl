AR      = ar 
ARFLAGS = -ru 
#
ARCH=cca.gnu

#
HARMLIBDIR=$(HM_LIB)/install/lib/
HARMMODDIR=$(HM_LIB)/src/
INCMOD=$(HARMMODDIR)/etrans/module -I$(HARMMODDIR)/arpifs/module -I$(HARMMODDIR)/trans/module -I$(HARMMODDIR)/ifsaux/module
INCODB=${HARMMODDIR}/odb/module
ODBSCRIPTS=$(HARMMODDIR)/odb/scripts/

GLDIR=$(HM_LIB)/util/gl/
INCGL=-I$(GLDIR)/mod

#
MPIDIR=$(MPICH_DIR)
DUMMYMPIDIR=$(HARMLIBDIR)

# gnu-scientific library required
GSLDIR=$(GSL_DIR)
GSLLIB=$(GSL_LIB)
GSLINC=$(GSL_INCLUDE)

#
BUFRLIBDIR=$(EMOS_LIB)
BUFRLIBNAM=
#

CC=cc -m64 -g -fopenmp
COPT=-O2 -rdynamic
CFLAGS=$(COPT) $(DEFS) -dynamic

#
FCFREE=-ffree-form
FCFIXED=-ffixed-form
AUTODBL=-fdefault-real-8 -fdefault-double-8 -DREAL_8
BYTESWAPIO=-fconvert=big-endian

FC=ftn -m64 -g -fopenmp
FOPT=-O3 -ffree-line-length-none -fbacktrace -fno-second-underscore -fno-range-check
DEFS=-DV40 -DNETHERLANDS

#
# when compiling for a given domain, check mod_domain for those supported. NETHERLANDS is valid for TEST 
#
# DEFS=-DV40 -DIBERIA
FFLAGS= $(FOPT) $(BYTESWAPIO) -dynamic $(DEFS)

#
LD=$(FC)
LDFLAGS=-dynamic -Wl,--as-needed -rdynamic -Wl,-M -Wl,-export-dynamic -fbacktrace -fconvert=big-endian -ffast-math
LIBS  = -L$(HARMLIBDIR) -lutilgl -lifsaux -lalgor -ltrans -letrans -larpifs -laladin -lmpa -lmse -lbiper -lodb -odbport -lCCMA -lECMA -lodbdummy 
LIBS += -L$(FFAALIBDIR) -lFA -loperabufr

MY_SYSLIBS = $(GSL_LIB)

SYSLIBS =  $(MY_SYSLIBS)
SYSLIBS += $(GRIB_API_LIB)
SYSLIBS += -L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf
SYSLIBS += -L$(HDF5_DIR)/lib -lhdf5
SYSLIBS += -lhugetlbfs

BINUTILS_ROOT=/project/hirlam/harmonie/auxlibs/binutils/gnu
SYSLIBS += -L$(BINUTILS_ROOT)/bfd -lbfd
SYSLIBS += -L$(BINUTILS_ROOT)/libiberty -liberty
SYSLIBS += -lz

PRESEARCH=-Wl,--start-group
POSTSEARCH=-Wl,--end-group

#
FFAABINDIR=$(HM_LIB)/util/RadarDAbyFA/$(ARCH)/bin/
FFAAMODDIR=$(HM_LIB)/util/RadarDAbyFA/$(ARCH)/mod/
FFAALIBDIR=$(HM_LIB)/util/RadarDAbyFA/$(ARCH)/lib/
#
