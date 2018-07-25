
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = RunSetUp.f90 ReadRadarData.f90 readFG.f90 rdradar.f90 Dump2FA.F90 Dump2FABAL.F90 su2buff.f90 print_geoinfo.f90 \
        ReadBogusRadarData.f90 rdbogusradar.f90 WriteBogusRadarData.f90 wrbogusradar.f90 RunSPSetUp.f90 \
        ReadPseudoOB.F90 ReadLETKFUA.F90 Dump2FABAL_LETKF.F90 ReadJBDAT96.F90 

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#

default: $(FOBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o
 
clean:
	@echo cleaning io
	-rm -f *.o *.i
 
# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90 .F90

.F90.o :
	$(FC) $(FFLAGS) -I$(ROOTDIR)/include/ -I$(INCMOD) -I../mod $(INCGL) -c $<

.f90.o :
	$(FC) $(FFLAGS) -I$(INCMOD) $(INCGL) -I../mod -c $<
