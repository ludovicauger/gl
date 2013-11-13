#!/bin/sh -f
#
# Script to setup OSM environment
# Author Gianpaolo Balsamo, ECMWF, May 2006
#
set -x
#cd $CODE_LOC
#rm -rf $CODE_LOC/surf || true
ARCH=ibm_power6
#
##===========================================
## get code from q2
#q2 tar_branch -b $BRANCH -t ${Q2CLIENTROOT}/${BRANCH}.tar -d surf
cd ${Q2CLIENTROOT} ; tar -cvf ${Q2CLIENTROOT}/${BRANCH}.tar surf
cd $TMPDIR
tar -xvf ${Q2CLIENTROOT}/${BRANCH}.tar
# Creating the compiled module direct
#
mkdir -p surf/offline/mods
#
# Adding the ibm dummy routine (for special IBM calls)
#
cat <<EOF_ibm > surf/module/ibm.F90
SUBROUTINE VDIV
! EMULATOR FOR IBM INTRINSIC FUNCTION
END SUBROUTINE VDIV
SUBROUTINE VLOG
! EMULATOR FOR IBM INTRINSIC FUNCTION
END SUBROUTINE VLOG
SUBROUTINE VEXP
! EMULATOR FOR IBM INTRINSIC FUNCTION
END SUBROUTINE VEXP
SUBROUTINE VREC
! EMULATOR FOR IBM INTRINSIC FUNCTION
END SUBROUTINE VREC
EOF_ibm
# 
# Adding the MODULE dir to config file (note this may require adjustments)
#
cat <<EOF_config > config.$ARCH
MODULE = "$PWD/surf/offline/mods" 
CDFLIB = -L/usr/local/apps/netcdf/3.6.3/LP64/lib -lnetcdf_c++ -lnetcdf
CDFINC = /usr/local/apps/netcdf/3.6.3/LP64/include
EMOSLIB = -L/usr/local/lib/metaps/lib/000370 -lemos.R64.D64.I32
FUNCINC = ../function
#

DEBUG = -g
DEBUG = -C -g
 OPT =  -qsuffix=cpp=F90 -O3 -qstrict -qfullpath -qinitauto=7FF7FFFF -qnosave -qsmp=omp -L/usr/local/lib/mass -lmass -NS32648
OPT2 =  -qsuffix=cpp=F90 -O3 -qstrict -qfullpath -qinitauto -qnosave -qsmp=omp -L/usr/local/lib/mass -lmass -NS32648

#OPT =  -qsuffix=cpp=F90 -qstrict -qfullpath -qinitauto=7FF7FFFF -qnosave -L/usr/local/lib/mass -lmass -NS32648
#OPT =  -b64 -qautodbl=dbl4 -qsuffix=cpp=F90 -qstrict -qfullpath -qinitauto -qnosave -qsmp=omp -L/usr/local/lib/mass -lmass

FFLAGS  = -c -I\$(CDFINC) \$(OPT) \$(DEBUG) -I\$(FUNCINC)  -qmoddir=\$(MODULE) -I\$(MODULE)
OFLAGS  = \$(OPT) \$(DEBUG) -I\$(MODULE)
CFLAGS  = -c -DPREC32

#openMP
FC = xlf90_r

EOF_config

# Locating the Makefiles into the surf subdirectories
# NOTE: If some Makefile is already present run "osm_clean.sc"
# to remove them. The same must be done before compiling with 
# IFS or SURF the standard compiler (i.e. compile.p -p surf)
#

find surf -name Makefile -print | xargs -I {} \rm -f {}

cat <<EOF_external > surf/external/Makefile
include ../../config.\$(ARCH)

SOURCE  = surfbc.F90 surfpp.F90 surfpps.F90 surfppstl.F90 surfppsad.F90 surfexcdriver.F90 surfexcdriverstl.F90 surfexcdriversad.F90 surfexcdrivers.F90 surf_inq.F90 surfdeallo.F90 surf_inq.F90 surfrad.F90 surfsebad.F90 surfseb.F90 surfsebtl.F90 surftstp.F90 susurf.F90

OBJECTS =	\$(SOURCE:.F90=.o)

.SUFFIXES:	.o .F .F90

.F.o :
	\$(FC) \$(FFLAGS) -I../include \$*.F
.F90.o :
	\$(FC) \$(FFLAGS) -I../include \$*.F90

all:	\$(OBJECTS)
	ar -rv surf.a \$(OBJECTS)

clean:
	\\rm -f \$(OBJECTS)

EOF_external

cat <<EOF_surfmodule > surf/module/Makefile
include ../../config.\$(ARCH)

SOURCE =ibm.F90 yos_cst.F90 yos_dim.F90 yos_lw.F90 yos_rad.F90 yos_rdi.F90 yos_soil.F90 yos_sw.F90 yos_thf.F90 yos_veg.F90 yos_exc.F90 yos_excs.F90 yos_ags.F90 abort_surf_mod.F90 yos_flake.F90 yos_ocean_ml.F90 yos_mlm.F90 sugridmlm_mod.F90 susflake_mod.F90 flakeene_mod.F90 flakerad_mod.F90 flake_driver_mod.F90 kpp_swfrac_mod.F90 kpp_abk80_mod.F90 kpp_interior_mix_mod.F90 kpp_wscale_mod.F90 kpp_bldepth_mod.F90 kpp_cpsw_mod.F90 kpp_blmix_mod.F90 kpp_kppmix_mod.F90 kpp_tridcof_mod.F90 kpp_tridmat_mod.F90 kpp_tridrhs_mod.F90 kpp_ocnint_mod.F90 tridag_mod.F90 source_e_mod.F90 oc_mlm_mod.F90 ocean_ml_driver_mod.F90 ocean_ml_driver_v2_mod.F90 cptave_mod.F90 srfene_mod.F90 srfwdif_mod.F90 srfi_mod.F90 srfrcg_mod.F90 srfrootfr_mod.F90 srfsn_mod.F90 srfsn_lwimp_mod.F90 srfsn_lwexp_mod.F90 srfsn_rsn_mod.F90 srft_mod.F90 srfwexc_mod.F90 srfwexc_vg_mod.F90 srfwinc_mod.F90 srfwl_mod.F90 srfwng_mod.F90 cotwo_mod.F90 ccetr_mod.F90 cotworestress_mod.F90 nitro_decline_mod.F90 srfcotwo_mod.F90 srfvegevol_mod.F90 sppcfl_mod.F90 sppgust_mod.F90 sppcfls_mod.F90 sppcflstl_mod.F90 sppcflsad_mod.F90 surfrad_ctl_mod.F90 surfseb_ctl_mod.F90 surfsebad_ctl_mod.F90 surfsebtl_ctl_mod.F90 surftstp_ctl_mod.F90 suscst_mod.F90 susthf_mod.F90 surwn_mod.F90 susrad_mod.F90 sussoil_mod.F90 susveg_mod.F90 sucotwo_mod.F90 susocean_ml_mod.F90 suvexc_mod.F90 suvexcs_mod.F90 susurf_ctl_mod.F90 voskin_mod.F90 vupdz0stl_mod.F90 vupdz0sad_mod.F90 vupdz0s_mod.F90 vupdz0_mod.F90 surfbc_ctl_mod.F90 surfpps_ctl_mod.F90 surfppstl_ctl_mod.F90 surfppsad_ctl_mod.F90 surfpp_ctl_mod.F90 vsurfstl_mod.F90 vsurfsad_mod.F90 vsurfs_mod.F90 vsurf_mod.F90 vsflx_mod.F90 vexcsstl_mod.F90 vexcssad_mod.F90 vexcss_mod.F90 vexcs_mod.F90 vevapstl_mod.F90 vevapsad_mod.F90 vevaps_mod.F90 vevap_mod.F90 surfexcdriverstl_ctl_mod.F90 surfexcdriversad_ctl_mod.F90 surfexcdrivers_ctl_mod.F90 surfexcdriver_ctl_mod.F90

OBJECTS =	\$(SOURCE:.F90=.o)

.SUFFIXES:	.o .F .F90

.F90.o :
	\$(FC) \$(FFLAGS) -I../include \$*.F90

all:	\$(OBJECTS)
	ar -rv module.a \$(OBJECTS)

EOF_surfmodule

cat <<EOF_offline > surf/offline/Makefile
include ../../config.\$(ARCH)

OFFLIB = driver/driver.a
SURFLIB = ../external/surf.a
MODLIB = ifsaux/module/module.a ../module/module.a module/module.a
PHECLIB = phys_ec/phys_ec.a setup/setup.a
UTILLIB = util/util.a
SOURCE = master1s.F90
OBJECTS = \$(SOURCE:.F90=.o)

.SUFFIXES:	.F90 .o

.F90.o :
	\$(FC) \$(IBM_FLAG) \$(DEBUG) \$(OPT) -c \$*.F90

a.out: \$(OBJECTS) \$(OFFLIB) \$(SURFLIB) \$(PHECLIB)
	\$(FC) \$(OPT) \$(OBJECTS) \$(OFFLIB) \$(PHECLIB) \$(SURFLIB) \$(MODLIB) \$(UTILLIB) \$(CDFLIB) \$(EMOSLIB)  \$(IBM_LINK)

EOF_offline

cat <<EOF_offlinedriver > surf/offline/driver/Makefile
include ../../../config.\$(ARCH)

SOURCE  =bilinear.F90 callpar1s.F90 cnt01s.F90 cnt21s.F90 cnt31s.F90 cnt41s.F90 cntend.F90 cpedia1s.F90 cpg1s.F90 dattim.F90 dtforc.F90 incdat.F90 intpf.F90 minmax.F90 rdclim.F90 rdcoor.F90 rdfvar.F90 rdres.F90 rdsupr.F90 stepo1s.F90 su0yom1s.F90 su0phy1s.F90 su1s.F90 sucdfres.F90 sucdfres_ocean_ml.F90 sucdh1s.F90 suct01s.F90 sudcdf.F90 sudim1s.F90 sudyn1s.F90 sufarme.F90 sufboreas.F90 sufcdf.F90 sufgrb.F90 suflake.F90 sufsnowmip2.F90 rdclimgrb.F90 rdcoorgrb.F90 rdsuprgrb.F90 rdfvargrb.F90 rdocean_ml.F90 sufddh.F90 sufcoldeporte.F90 sufcabauw87r23.F90 sufcabauw9596.F90 suffife.F90 sufloobos.F90 sufmobi.F90 sufsebe.F90 sufspeuld.F90 sufsmosrex03.F90 sufmurex.F90 sufavign.F90 sufsahel.F90 suflitf.F90 sugc1s.F90 sugdi1s.F90 sugp1s.F90 sugpd1s.F90 suinif1s.F90 sulun1s.F90 supcdf.F90 suphec.F90 surdi1s.F90 surip.F90 updcal.F90 upddiag.F90 updtim1s.F90 wrtclim.F90 wrtd1s.F90 wrtdcdf.F90 wrtp1s.F90 wrtpcdf.F90 wrtres.F90 wrtres_ocean_ml.F90

OBJECTS = \$(SOURCE:.F90=.o)

.SUFFIXES:	.o .F90

.F90.o :
	\$(FC) \$(FFLAGS) \$(CDFINC) -I../namelist -I../../interface -I ../additional/include -o \$@ \$*.F90

all:	\$(OBJECTS)
	ar -rv driver.a \$(OBJECTS)

clean:
	\\rm -f \$(OBJECTS)

EOF_offlinedriver

cat <<EOF_offlinemodule > surf/offline/module/Makefile
include ../../../config.\$(ARCH)

SOURCE1 = ptrgp1s.F90 ptrgpd1s.F90 yoerdi1s.F90 yoesoil1s.F90 yomcc1s.F90 yomct01s.F90 yomcdh1s.F90 yomdphy.F90 yomdyn1s.F90 yomforc1s.F90 yomgc1s.F90 yomgdi1s.F90 yomgf1s.F90 yomgp1s0.F90 yomgp1s1.F90 yomgp1sa.F90 yomgpd1s.F90 yomlog1s.F90 yomlun1s.F90 yomdim1s.F90

# NOT CONSIDERED yoeveg.F90
SOURCE2 = yoephy.F90 yoerad.F90 yoerdi.F90 yoerip.F90 yoelw.F90 yoesw.F90 yoethf.F90 yoevdf.F90 yoevdfs.F90 yomcst.F90 yomjfh.F90 yomrip.F90

OBJECTS1= \$(SOURCE1:.F90=.o)
OBJECTS2= \$(SOURCE2:.F90=.o)
OBJECTS = \$(OBJECTS1) \$(OBJECTS2)

.SUFFIXES:
.SUFFIXES:	.o .F90

.F90.o :
	\$(FC) \$(FFLAGS) \$*.F90

all:	\$(OBJECTS)
	ar -rv module.a \$(OBJECTS)

clean:
	\\rm -f \$(OBJECTS)

EOF_offlinemodule

cat <<EOF_offlinephys_ec > surf/offline/phys_ec/Makefile
include ../../../config.\$(ARCH)

SOURCE  = sulwn.F90 surdi.F90 suswn.F90 suvdf.F90 suvdfs.F90 vdfdifc.F90 vdfdifh1s.F90 vdfdifm1s.F90 vdfincr.F90 vdfmain1s.F90

OBJECTS =       \$(SOURCE:.F90=.o)

.SUFFIXES:	.o .F90

.F90.o :
	\$(FC) \$(FFLAGS) -I../../interface -I../additional/include \$*.F90

all:	\$(OBJECTS)

	ar -rv phys_ec.a \$(OBJECTS)

clean:

	\\rm -f \$(OBJECTS)

EOF_offlinephys_ec

cat <<EOF_offlinesetup > surf/offline/setup/Makefile
include ../../../config.\$(ARCH)

SOURCE  = sucst.F90

OBJECTS = \$(SOURCE:.F90=.o)

.SUFFIXES:	.o .F90

.F90.o :
	\$(FC) \$(FFLAGS) -I../additional/include \$*.F90

all:	\$(OBJECTS)
	ar -rv setup.a \$(OBJECTS)

clean:
	\\rm -f \$(OBJECTS)

EOF_offlinesetup

cat <<EOF_offlineutil > surf/offline/util/Makefile
include ../../../config.\$(ARCH)

SOURCE  = mpl_mod_ctl.F90 abor1.F90

OBJECTS =	\$(SOURCE:.F90=.o)

.SUFFIXES:	.o .F90

.F90.o :
	\$(FC) \$(FFLAGS) -o \$@ \$*.F90

all:	\$(OBJECTS)
		ar -rv util.a \$(OBJECTS)

clean:
		\\rm -f \$(OBJECTS)

EOF_offlineutil

cat <<EOF_offlineifsaux > surf/offline/ifsaux/module/Makefile
IFS= module.a

include ../../../../config.\$(ARCH)

SOURCE  = parkind1.F90 yomhook.F90

OBJECTS = \$(SOURCE:.F90=.o)

.SUFFIXES:
.SUFFIXES:	.o .F90

.F90.o :
	\$(FC) \$(FFLAGS) \$(CP_OPT) \$*.F90

all:	\$(OBJECTS)
		ar -rv module.a \$(OBJECTS)

clean:
	\\rm -f \$(OBJECTS)
# DO NOT DELETE THIS LINE - used by make depend
PARKIND1.mod:	.//parkind1.o
YOMHOOK.mod:	.//parkind1.o

EOF_offlineifsaux
#
# End fo script
#
