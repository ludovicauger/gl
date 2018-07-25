
include $(CONFIGFILE)

# --------------------------------------------------------------------
# FORTRAN sources

FSRCS = mod_nml.f90 mod_kons.f90 mod_domain.F90 mod_mpi.f90 mod_luio.f90 \
        mod_obs.F90 mod_radar.f90 mod_jb.f90 \
        mod_flds.f90 mod_fldalgn.f90 mod_radarobop.f90 mod_clsver.f90 mod_intf.f90 \
        mod_greenf.f90 mod_solbas.f90 mod_oper.f90

FOBJS := $(addsuffix .o, $(basename $(FSRCS)))

# -------------------------------
#

default: $(FOBJS)
	$(AR) $(ARFLAGS) ../lib/libFA.a *.o
 
clean:
	@echo cleaning modules
	-rm -f *.o *.i
 
# ---------------------------------------------
# suffix rules
#

.SUFFIXES : .o .f90 .F90

.F90.o :
	$(FC) $(FFLAGS) $(INCGL) -I../mod -c $<
	mv *.mod ../mod/

.f90.o :
	$(FC) $(FFLAGS) $(INCGL) -I../mod -c $<
	mv *.mod ../mod/ 
