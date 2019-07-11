SUBROUTINE STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDCONF, YDSPEC, YDVARBC)

!**** *STEPO*  - Controls integration job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE INTEGRATION

!**   Interface.
!     ----------
!        *CALL* *STEPO(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF           (in)
!   1   : configuration of IOPACK        IO handling
!   2+3 : configuration of (E)TRANSINVH  inverse transforms
!   4   : configuration of SCAN2M        grid point computations   (under SCAN2M*)
!   6   : configuration of OBS           comparison to observations(under SCAN2M*)
!   7   : configuration of ECOUPL1       coupling for LAM models
!   8   : configuration of (E)TRANSDIRH  direct transforms
!   9   : configuration of (E)SPC..      spectral space computations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   J.Vivoda     : 03-2002  PC schemes for NH dynamics (LPC_XXXX keys)
!   V.Guidard&C.Fischer: 02-09-30 3dfgat coupling switched on for Aladin
!   R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!   P.Termonia   : 03-04-15 call ecoupl1 out of transform package
!   R. El Khatib : 03-04-17 Fullpos improvemnts
!   R. El Khatib : 03-04-18 Phasing aladin with improved fullpos
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   08-Feb-2005 K. Yessad  NH model in ARPEGE 
!   16-Feb-2006 R. Zaaboul call to surfex diagnotstics
!   22-Nov-2005 D.Salmond & M.Hortal  Mods for coarser/finer physics
!   11-Jan-2008 Y.Seity Remove call to aro_surf_diagh for surfex 
!                      (replaced by CDCONF(1:1)='S'in iopack)
!   13-Jan-2009 F. Vana   remove useless LSPC_FROM_DI key
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Sep 2010): organigramme simplification.
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!   R. El Khatib 27-02-2011 Prepare for automatic alloc of arrays needed for spectral nudging
!   L. Magnusson 12-07-13: Option added to call relaxation
!   K. Yessad (Dec 2011): various contributions.
!   R. El Khatib : 01-Mar-2012 LFPOS => NFPOS
!   R. El Khatib 17-07-2012 Fullpos move away
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling
!   Y. Seity 13-02-2014 apply spectral relaxation only at corrector step
!   P. Brousseau (Feb 2014) : IAU
!   K. Yessad (July 2014): Move some variables.
!     F. Vana  05-Mar-2015  Support for single precision
!     A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument
!      R. El khatib 22-Feb-2016 NSTEP passed to opdis

! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : YRDYN
USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART, RVSTART, RTIMEF
USE YOMCT0   , ONLY : NCONF, LR2D, LOPDIS, LCANARI, LOBS, LOBSC1, LOBSREF, LELAM
USE YOMRIP   , ONLY : YRRIP
USE YOMMP0   , ONLY : NPROC
USE YOMDYNA  , ONLY : LRUBC
USE YOMCT3   , ONLY : NSTEP
USE YOMLDDH  , ONLY : YRLDDH
USE YOMECTAB , ONLY : YECVAR
USE YOMVRTL  , ONLY : L131TL, LOBSTL
USE YOMCOAPHY, ONLY : YRCOAPHY
USE YOMSPSDT , ONLY : LSPSDT,LSPG_SDT, YSPSDT_AR1, YSPSDT_AR1P1, YSPSDT_AR1P2, YSPSDT_AR1P3,&
     & YGPSDT, LWRITE_ARP,&
     & XCLIP_RATIO_SDT, SDEVTOT_SDT, LCLIP_GRID_SDT,&
     & LWRPATTRUN_SDT, COPATTRUN_SDT, NSTEP_PATTRUN, COPATSP_SDT, COPATGP_SDT,&
     & NSEED_SDT, LRESETSEED_SDT, LUSESETRAN_SDT
USE SPECTRAL_ARP_MOD ,    ONLY : EVOLVE_ARP, EVOLVE_ARP_SPG, SUM_ARPS, SET_SEED_ARP
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), SPECTRAL_NORM
USE SPP_MOD  , ONLY : YSPP_CONFIG,YSPP
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD, CLIP_GRID
USE ELBC0A_MOD,ONLY : NECRIPL, NECOTL, LESPCPL, LUNBC
USE ELBC0B_MOD,ONLY : YRELBC0B
USE SPNG_MOD , ONLY : YRSPNG
USE MPL_MODULE, ONLY : MPL_ALLREDUCE
USE YOMRLX   , ONLY : LRLXG
USE YOMTRAJ  , ONLY : TRAJEC
USE YOMIAU   , ONLY : LIAU     ,NSTARTIAU,NSTOPIAU
USE YOMGPIAU , ONLY : GPIAUGFL
USE VARBC_CLASS, ONLY : CLASS_VARBC

!      -----------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)         :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)          :: YDMTRAJ
CHARACTER(LEN=9)  ,INTENT(IN)       :: CDCONF 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

!      -----------------------------------------------------------
CHARACTER(LEN=1)   :: CLCONF_TRANSDIR
INTEGER(KIND=JPIM) :: ISPEC2, ISPEC2V
INTEGER(KIND=JPIM) :: IJUM
INTEGER(KIND=JPIM) :: ISEED, ISEEDX
INTEGER(KIND=JPIM) :: JKGLO,ICEND,IBL
INTEGER(KIND=JPIM) :: JARP

LOGICAL :: LLFGAT, LLCALL_POSDDH
LOGICAL :: LLESPCL      ! do spectral nudging in LAM models
LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LLIAU        ! do IAU
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point YDFIELDS%YRGFL%GFL
LOGICAL :: LL_DFISTEP

REAL(KIND=JPRD) :: ZCT, ZVT, ZWT
REAL(KIND=JPRB) :: ZJUM
REAL(KIND=JPRB), DIMENSION(YGPSDT%NG2D) :: ZMIN2D, ZMAX2D

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "ecoupl1.intfb.h"
#include "ecoupl2.intfb.h"
#include "espcm.intfb.h"
#include "etransdirh.intfb.h"
#include "etransinvh.intfb.h"
#include "gpiau.intfb.h"
#include "evolve_spp.intfb.h"
#include "gpnspng.intfb.h"
#include "gridpoint_norm.intfb.h"
#include "iopack.intfb.h"
#include "obsv.intfb.h"
#include "obsvad.intfb.h"
#include "opdis.intfb.h"
#include "posddh.intfb.h"
#include "scan2m.intfb.h"
#include "setran.intfb.h"
#include "spec2grid.intfb.h"
#include "spcm.intfb.h"
#include "spc2m.intfb.h"
#include "transdirh.intfb.h"
#include "transinvh.intfb.h"
#include "relaxgp.intfb.h"
#include "updobs.intfb.h"
#include "write_grid_grib.intfb.h"
#include "write_spec_grib.intfb.h"
#include "zeroddh.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('STEPO',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP)

ASSOCIATE(NPHYINT=>YRCOAPHY%NPHYINT, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LFINDVSEP=>YRDYN%LFINDVSEP, NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & NSITER=>YRDYN%NSITER, NVSEPC=>YRDYN%NVSEPC, NVSEPL=>YRDYN%NVSEPL, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, &
 & LHDOUFD=>YRLDDH%LHDOUFD, LHDOUFG=>YRLDDH%LHDOUFG, LHDOUFZ=>YRLDDH%LHDOUFZ, &
 & LHDOUP=>YRLDDH%LHDOUP, &
 & NSPEC2V=>YDMP%NSPEC2V, NSPEC2VF=>YDMP%NSPEC2VF, &
 & NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP, &
 & SD_VD=>YDSURF%SD_VD, SD_VF=>YDSURF%SD_VF, SD_VV=>YDSURF%SD_VV, &
 & SD_VX=>YDSURF%SD_VX, SD_WS=>YDSURF%SD_WS, SP_CI=>YDSURF%SP_CI, &
 & SP_CL=>YDSURF%SP_CL, SP_RR=>YDSURF%SP_RR, SP_SB=>YDSURF%SP_SB, &
 & SP_SG=>YDSURF%SP_SG, SP_X2=>YDSURF%SP_X2)
!      -----------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

! Timestepping on grid-point GFL is done when both:
! - grid-point calculations are required
! - direct spectral transforms are required
LL_TST_GPGFL=(CDCONF(7:8) /= '00')

CALL USER_CLOCK(PELAPSED_TIME=ZWT,PTOTAL_CP=ZCT,PVECTOR_CP=ZVT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
IJUM=NINT(MAX(ZJUM/100._JPRB,1.0_JPRB))
IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0.OR.(NCONF == 1.OR.NCONF == 302))THEN
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO   '',A9)') NSTEP,CDCONF
ENDIF

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPO   ',ZCT,ZVT,ZWT,RSTART,RTIMEF,NSTEP)
ENDIF

LLFGAT=(NCONF == 1.OR.NCONF == 302).AND.(NSTOP <= 1).AND.(YECVAR%NTSLOTNO > 1).AND.LOBSC1

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  LLCPL = (YRELBC0B%LECOBI.AND.NECRIPL == 1.AND..NOT.LRUBC) .AND.((&
   & CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(6:6) == '1')) .AND.(&
   & NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF == 302.OR.&
   & NCONF/100 == 7.OR.NCONF == 801.OR.((&
   & NCONF/100==1).AND.(NSTOP>0)).OR.(&
   & NECOTL < 0.AND.(NCONF == 401.OR.NCONF == 501.OR.NCONF == 601)) )  
ELSE
  LLCPL=.FALSE.
ENDIF

IF (CDCONF(7:7)=='D') THEN
  LL_DFISTEP=.TRUE.
ELSE
  LL_DFISTEP=.FALSE.
ENDIF

!     ------------------------------------------------------------------

!*       1.    IO (TRAJECTORY,POST-PROC.,RESTART)
!              ----------------------------------

IF(CDCONF(1:1) /= '0')THEN
  CALL IOPACK(YDGEOMETRY,YDFIELDS,YDGFL5,CDCONF(1:1), YDSPEC)
ENDIF

!     ------------------------------------------------------------------

!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0') THEN
  IF (LELAM) THEN
    CALL ETRANSINVH(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,CDCONF, YDSPEC)
  ELSE
    CALL TRANSINVH(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CDCONF, YDSPEC)
  ENDIF
  
  !--------
  ! Relaxation
  IF (LRLXG .AND. NSTEP > 1) THEN
    CALL RELAXGP(YDGEOMETRY,YDGFL,YDGMV,YDSPEC)
  ENDIF  

  IF (LSPSDT.AND.(CDCONF(2:2)=='A')) THEN
    CALL SUM_ARPS(  YSPSDT_AR1 )
    CALL SPECTRAL_NORM(YSPSDT_AR1%SF,    '  STEPO, YSPSDT_AR1(1,...), ')
    CALL SPECTRAL_NORM(YSPSDT_AR1%SFSUM, '  STEPO, YSPSDT_AR1( sum ), ')
    CALL SPEC2GRID(YDGEOMETRY, YSPSDT_AR1%SFSUM, YGPSDT )
    CALL GRIDPOINT_NORM(YDGEOMETRY, YGPSDT, '  STEPO, YGPSDT  , ')
    !
    !    clip if required
    !
    IF (LCLIP_GRID_SDT) THEN
      ZMIN2D(:)= -XCLIP_RATIO_SDT * SDEVTOT_SDT 
      ZMAX2D(:)=  XCLIP_RATIO_SDT * SDEVTOT_SDT 
      CALL CLIP_GRID(YGPSDT, PMIN2D=ZMIN2D, PMAX2D=ZMAX2D)
      CALL GRIDPOINT_NORM(YDGEOMETRY, YGPSDT, '  STEPO, YGPSDT[clipped] , ')
    ENDIF
    !
    !    write multiplicative noise
    !
    IF (LWRITE_ARP) THEN
      CALL WRITE_GRID_GRIB(YDGEOMETRY, COPATGP_SDT ,YGPSDT,CDMODE='a')
    ENDIF
    IF (LWRPATTRUN_SDT.AND.(NSTEP==NSTEP_PATTRUN)) THEN
      CALL WRITE_SPEC_GRIB(YDGEOMETRY,COPATTRUN_SDT, YSPSDT_AR1%SF,CDMODE="w")
    ENDIF
  ENDIF
  IF (YSPP_CONFIG%LSPP.AND.(CDCONF(2:2)=='A')) THEN
    DO JARP=1,YSPP%N2D
      CALL SPECTRAL_NORM(YSPP%SP_ARP(JARP)%SF, 'YSPP%SP_ARP['//TRIM(YSPP%LAB_ARP(JARP)) //']')
      CALL SPEC2GRID(YDGEOMETRY, YSPP%SP_ARP(JARP)%SF, YSPP%GP_ARP(JARP) )
      CALL GRIDPOINT_NORM(YDGEOMETRY, YSPP%GP_ARP(JARP), 'YSPP%GP_ARP['// TRIM(YSPP%LAB_ARP(JARP)) //']')
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF(CDCONF(3:8) /= '000000') THEN

  IF (NCONF == 1.OR.NCONF==302) THEN
    IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) THEN
      CALL ZERODDH(YDDIMV)
    ENDIF
  ENDIF
  CALL SCAN2M(YDGEOMETRY,YDFIELDS, YDGMV5, CDCONF, LL_TST_GPGFL, LL_DFISTEP,&
    & YDSPEC, TRAJEC(NSTEP))
  IF (NPROC > 1.AND.LFINDVSEP) THEN
    CALL GSTATS(521,0)
    CALL MPL_ALLREDUCE(NVSEPC,'MAX',CDSTRING='STEPO:')
    CALL MPL_ALLREDUCE(NVSEPL,'MAX',CDSTRING='STEPO:')
    CALL GSTATS(521,1)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

IF(LOBS.AND.(CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'V')&
   & .AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL)&
   & .AND..NOT.((LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))))) THEN  

  ! Decide on whether to do direct and/or adjoint Jo computations
  IF (LCANARI) THEN
    CALL OBSV(YDGEOMETRY,YDVARBC,'DI')
  ELSEIF (LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))) THEN
    CALL OBSV(YDGEOMETRY,YDVARBC,'DI')
  ELSEIF ((NCONF == 131).AND..NOT.LOBSREF) THEN
    IF (L131TL) THEN
      CALL OBSVAD(YDGEOMETRY,YDVARBC)
    ELSE
      IF (.NOT.LOBSTL) THEN
        CALL OBSV(YDGEOMETRY,YDVARBC,'DA')
      ELSE
        CALL ABOR1('STEPO ERROR : TL OBS OPER NEEDS TL MODEL')
      ENDIF
    ENDIF
  ELSE
    CALL ABOR1('STEPO ERROR : UNKNOWN WAY TO USE OBSERVATIONS')
  ENDIF

  IF(.NOT.LCANARI) THEN
    CALL UPDOBS(YECVAR%NTSLOTNO)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    DIAGNOSTICS.
!              ------------

LLCALL_POSDDH=(NCONF == 1.OR.NCONF == 302)&
& .AND.(CDCONF(4:4) /= '0').AND.(CDCONF(4:4) /= 'X')&
& .AND.(LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP)&
& .AND.(NCURRENT_ITER == 0 .AND. NPHYINT == 0)
IF (LLCALL_POSDDH) THEN
  CALL POSDDH(YDDIMV,YDSURF)
ENDIF

!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(7:8) /= '00')THEN
  CLCONF_TRANSDIR=CDCONF(8:8)
  IF (LLCPL) THEN
    CALL ECOUPL1(YDGEOMETRY,YDGFL,YDGMV,LL_DFISTEP)
    IF(LUNBC) CALL ECOUPL2(YDGEOMETRY,YDGFL,YDGMV,LL_DFISTEP)
  ENDIF
  IF (LELAM) THEN
    CALL ETRANSDIRH(YDGEOMETRY,YDGFL,YDGMV,CLCONF_TRANSDIR, YDSPEC)
  ELSE
    CALL TRANSDIRH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CLCONF_TRANSDIR, YDSPEC)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF (CDCONF(9:9) /= '0') THEN
  LLIAU=LIAU.AND.(NSTEP>=NSTARTIAU).AND.(NSTEP<=NSTOPIAU).AND.(NCURRENT_ITER==NSITER)
  !*    standard spectral computations
  IF (LELAM) THEN
    IF (LR2D) THEN
      CALL ABOR1('STEPO : ESPC2M DOES NOT EXIST')
    ELSE
      LLESPCL=LESPCPL.AND.MOD(NSTEP,YRELBC0B%NEFRSPCPL)==0.AND.NCURRENT_ITER==NSITER
      IF (LLESPCL) THEN
        ISPEC2=NSPEC2
        ISPEC2V=MAX(NSPEC2V,NSPEC2VF)
      ELSE
        ISPEC2=0
        ISPEC2V=0
      ENDIF
      CALL ESPCM(YDGEOMETRY,CDCONF(9:9),LLESPCL,LLIAU,ISPEC2,ISPEC2V,YDLAP,YDGEOMETRY%YRELAP, YDSPEC)
    ENDIF
  ELSE
    IF (LR2D) THEN
      CALL SPC2M(YDGEOMETRY,CDCONF(9:9),YDLAP,YDSPEC)
    ELSE
      CALL SPCM(YDGEOMETRY,CDCONF(9:9),YDLAP,YDSPEC)
    ENDIF
  ENDIF

 ! IAU only coded for LAM case 
  IF (LLIAU) THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      CALL GPIAU(NPROMA,NFLEVG,1,ICEND,GFL(:,:,:,IBL),GPIAUGFL(:,:,1,IBL))
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

  ! new sponge for 2D and 3D models (grid-point GFL only).
  ! in all cases must be done after "scan2m" transfer GFL=GFLT1.
  ! for coupled fields in LAM models must be done after coupling.
  IF (YRSPNG%LNSPONGE) THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      CALL GPNSPNG(NPROMA,NFLEVG,1,ICEND,GFL(:,:,:,IBL))
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

  IF (LSPSDT.AND.CDCONF(9:9) == 'A') THEN
    IF (LRESETSEED_SDT) THEN
      ISEEDX=NSEED_SDT+NSTEP*256
      IF (LUSESETRAN_SDT) THEN
        CALL SETRAN( ISEEDX, KOUTSEED=ISEED)
      ELSE
        ISEED=ISEEDX
      ENDIF
      WRITE(NULOUT,'(''STEPO: Using seed '',I12,'' for YSPSDT_AR1 evolution in NSTEP='',I12)')  ISEED, NSTEP
      CALL SET_SEED_ARP(YSPSDT_AR1, ISEED)
    ENDIF
    IF (LSPG_SDT) THEN
      CALL EVOLVE_ARP_SPG(YSPSDT_AR1,YSPSDT_AR1P1,YSPSDT_AR1P2,YSPSDT_AR1P3)
    ELSE
      CALL EVOLVE_ARP(YSPSDT_AR1)
    ENDIF
    IF (LWRITE_ARP) THEN
      CALL WRITE_SPEC_GRIB(YDGEOMETRY,COPATSP_SDT, YSPSDT_AR1%SF,CDMODE='a')
    ENDIF
  ENDIF
  IF (YSPP_CONFIG%LSPP.AND.CDCONF(9:9) == 'A') THEN
    CALL EVOLVE_SPP(YSPP_CONFIG,YSPP)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPO',1,ZHOOK_HANDLE)
END SUBROUTINE STEPO
