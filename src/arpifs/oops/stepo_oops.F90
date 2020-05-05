SUBROUTINE STEPO_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,PTRAJEC_OOPS,CDCONF)

!**** *STEPO_OOPS*  - Controls integration job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE INTEGRATION

!**   Interface.
!     ----------
!        *CALL* *STEPO_OOPS(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF           (in)
!   1   : configuration of IOPACK        IO handling
!   2+3 : configuration of (E)TRANSINVH  inverse transforms
!   4   : configuration of SCAN2M        grid point computations   (under SCAN2M*)
!   6   : configuration of OBS           comparison to observations(under SCAN2M*)
!   7+8 : configuration of (E)TRANSDIRH  direct transforms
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
!   J.Hague      : 08-2013  Abreiviated version of STEPO for OOPS
!   R. El Khatib 02-Oct-2014 gp_model allocating large arrays on heap or stack
!   K. Yessad (July 2014): Move some variables.
!   F. Vana  05-Mar-2015  Support for single precision
!   R. El khatib 22-Feb-2016 NSTEP passed to opdis
!   K. Yessad (June 2017): Introduce NHQE model.
!   R. El Khatib : 31-Jan-2019 fix for single precision compilation
! End Modifications
!------------------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE PARKIND1           , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT
USE YOMTIM             , ONLY : RSTART, RVSTART, RTIMEF
USE YOMCT0             , ONLY : NCONF, LR2D, LOPDIS, LOBS, LOBSC1, LOBSREF,&
 &                              LELAM, LSPRT, NFRPOS, NPOSTS, NPOSTSMIN
USE YOMCT1             , ONLY : N1POS
USE YOMCT3             , ONLY : NSTEP
USE YOMVRTL            , ONLY : L131TL, LOBSTL
USE YOMSPSDT           , ONLY : YSPPT_CONFIG
USE YOMMP0             , ONLY : NPROC
USE YOMRLX             , ONLY : LRLXG
USE YOMTRAJ_OOPS       , ONLY : TRAJ_TYPE_OOPS
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=) ,SPECTRAL_FIELD
USE FULLPOS_OOPS_MOD   , ONLY  : FP_PROCESS
USE FULLPOS            , ONLY : TFPOS, TFPDATA

!      -----------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         , INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         , INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE_OOPS), INTENT(INOUT) :: PTRAJEC_OOPS
CHARACTER(LEN=9)    , INTENT(IN)    :: CDCONF

!      -----------------------------------------------------------
INTEGER(KIND=JPIM) :: IJUM
INTEGER(KIND=JPIM) :: JKGLO,ICEND,IBL
INTEGER(KIND=JPIM) :: ISTEP

LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point YDFIELDS%YRGFL%GFL

REAL(KIND=JPRB) :: ZJUM, ZMDLTIME
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT, ZT2

LOGICAL :: LL_DFISTEP=.FALSE. ! defined and set to .FALSE. for calls to SCAN2M
                              ! GP_MODEL in pre-cycle CY41 (Stephane MARTINEZ)
INTEGER(KIND=JPIM) :: NSTPW
LOGICAL :: LLSTOP,LLWRRW
LOGICAL :: LLTIMER, LLDATER, LLPLPP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE(TFPOS) :: YLFP_OBJ
TYPE(TFPDATA) :: YLFPDATA
INTEGER(KIND=JPIM) :: IPOSTS((NSTEP+1)/NFRPOS:(NSTEP+1)/NFRPOS)
REAL(KIND=JPRB) :: ZTIME

CHARACTER(LEN=1) :: CLCONF_TRANSDIR
CHARACTER(LEN=1) :: CLENV
!      -----------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "opdis.intfb.h"
#include "scan2m_oops.intfb.h"
#include "relaxgp.intfb.h"
#include "spcm.intfb.h"
!#include "spnorm.intfb.h"
#include "ctvtot.intfb.h"
!#include "gpnorm_gfl.intfb.h"
#include "transdirh.intfb.h"
#include "transinvh.intfb.h"
#include "wvcouple.intfb.h"
#include "logdis.intfb.h"
#include "monio_t.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('STEPO_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDSPEC=>YDFIELDS%YRSPEC, YDFPOS=>YDFIELDS%YFPOS,&
 & YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDDYN=>YDMODEL%YRML_DYN%YRDYN, &
 & YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YDLDDH=>YDMODEL%YRML_DIAG%YRLDDH,YGFL=>YDMODEL%YRML_GCONF%YGFL, &
 & YDEWCOU=>YDMODEL%YREWCOU, &
 & YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & LWCOU=>YDEWCOU%LWCOU, &
 & LVOR=>YDDIMF%LVOR, NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LFINDVSEP=>YDDYN%LFINDVSEP, NCURRENT_ITER=>YDDYN%NCURRENT_ITER, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, &
 & YT0=>YDGMV%YT0, YT1=>YDGMV%YT1, &
 & LHDOUFD=>YDLDDH%LHDOUFD, LHDOUFG=>YDLDDH%LHDOUFG, LHDOUFZ=>YDLDDH%LHDOUFZ, &
 & LHDOUP=>YDLDDH%LHDOUP, &
 & NBSETLEV=>YDMP%NBSETLEV, NBSETSP=>YDMP%NBSETSP, &
 & NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP, &
 & SD_VD=>YDSURF%SD_VD, SD_VF=>YDSURF%SD_VF, SD_VV=>YDSURF%SD_VV, &
 & SD_VX=>YDSURF%SD_VX, SD_WS=>YDSURF%SD_WS, SP_CI=>YDSURF%SP_CI, &
 & SP_CL=>YDSURF%SP_CL, SP_RR=>YDSURF%SP_RR, SP_SB=>YDSURF%SP_SB, &
 & SP_SG=>YDSURF%SP_SG, SP_X2=>YDSURF%SP_X2)
!      -----------------------------------------------------------

!WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP '',I4)')NSTEP
!CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSPEC)
!CALL GPNORM_GFL(YDGEOMETRY,YDGFL)

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

LL_TST_GPGFL=(CDCONF(7:8) /= '00')

RSTART=0.0_JPRB
RVSTART=0.0_JPRB
RTIMEF=0.0_JPRB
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
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO_OOPS   '',A9)') NSTEP,CDCONF
ENDIF

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPO   ',ZCT,ZVT,ZWT,RSTART,RTIMEF,NSTEP)
ENDIF

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  CALL ABOR1("STEPO_OOPS Not Coded for LELAM=T")
ELSE
  LLCPL=.FALSE.
ENDIF
!     ------------------------------------------------------------------
!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF (CDCONF(3:7) /= '00000') THEN
!  IF (CDCONF(4:4) == '0') THEN

    CALL SCAN2M_OOPS(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL,CDCONF,LL_TST_GPGFL,LL_DFISTEP,YDSPEC,PTRAJEC_OOPS)

ENDIF  ! CDCONF(4:4) /= '0'

IF(YDMODEL%YRML_PHY_EC%YREPHY%LFPOS_EC_PHYS) THEN
  WRITE(NULOUT,*) 'STEPO_OOPS CALLING FP_PROCESS IN LAGGED MODE',YDMODEL%YRML_PHY_EC%YREPHY%LFPOS_EC_PHYS
  ISTEP=NSTEP
  NSTEP=0
  ZTIME = YDMODEL%YRML_GCONF%YRRIP%TSTEP*NSTEP
  CALL FP_PROCESS(YDMODEL,YDFPOS,YLFPDATA,YDFIELDS,NSTEP,KLAG=2)
  YDMODEL%YRML_PHY_EC%YREPHY%LFPOS_EC_PHYS = .FALSE.
  NSTEP=ISTEP
ENDIF

IF (NPROC > 1) THEN
  IF (LFINDVSEP) CALL ABOR1("STEPO_OOPS Not coded LFINDVSEP=T")
ENDIF

!     ------------------------------------------------------------------
!*       4.    JO COMPUTATION
!              --------------

IF (LOBS.AND.(CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'V')&
   & .AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL)&
   & .AND..NOT.((LOBSC1.OR.((NCONF == 131).AND.(LOBSREF))))) THEN
  CALL ABOR1("STEPO_OOPS not coded for JO Computation")
ENDIF
!     ------------------------------------------------------------------
!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF (CDCONF(8:8) /= '0')THEN
  CLCONF_TRANSDIR=CDCONF(8:8)
  IF (LLCPL) CALL ABOR1("STEPO_OOPS Not coded for LLCPL=T")
  CALL TRANSDIRH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CLCONF_TRANSDIR,YDMODEL%YRML_GCONF%YRDIMF%NFTHER,YDSPEC)
ENDIF ! CDCONF(8:8) /= '0'

!     ------------------------------------------------------------------
!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF (CDCONF(9:9) /= '0') THEN
   IF (LR2D) CALL ABOR1("STEPO_OOPS Not Coded for LR2D=T")
   IF (YDMODEL%YRML_DYN%YRSPNG%LNSPONGE) CALL ABOR1("STEPO_OOPS NOT CODED FOR LNSPONGE=T")
   IF (YSPPT_CONFIG%LSPSDT) CALL ABOR1("STEPO_OOPS NOT CODED FOR LSPSDT=T")

   CALL SPCM(YDGEOMETRY,YDMODEL,CDCONF(9:9),YDSPEC,YDGMV)
ENDIF

!     ------------------------------------------------------------------
!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF (CDCONF(2:2) /= '0') THEN

  CALL MONIO_T((NSTEP+1)/NFRPOS,YDMODEL%YRML_GCONF%YRRIP,IPOSTS((NSTEP+1)/NFRPOS:),N1POS,NFRPOS, &
   & NPOSTS,KN___TSMIN=NPOSTSMIN)
  LLPLPP=(IPOSTS((NSTEP+1)/NFRPOS) == 1.AND.MOD(NSTEP+1,NFRPOS) == 0)
  CALL TRANSINVH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,YDMODEL%YRML_DIAG,YDMODEL%YRML_GCONF, &
 &               YDMODEL%YRML_DYN%YRDYN%LRFRIC,YDMODEL%YRML_DYN%YRDYN%RKRF,CDCONF,YDSPEC,LDFPOS=LLPLPP)

  IF (LRLXG) THEN
    CALL RELAXGP(YDGEOMETRY,YDGFL,YDGMV,YGFL,YDSPEC)
  ENDIF

  IF (YSPPT_CONFIG%LSPSDT.AND.(CDCONF(2:2)=='A')) THEN
    CALL ABOR1("STEPO_OOPS NOT CODED FOR LSPSDT.AND.(CDCONF(2:2)==A")
  ENDIF

ENDIF ! CDCONF(2:2) /= '0'

!*       2.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T

IF (LSPRT) THEN
  CALL GSTATS(1033,0)
  IF (CDCONF(3:3)=='A'.OR.CDCONF(3:3)=='B'.OR.CDCONF(3:3)=='1') THEN
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      CALL CTVTOT(YDGEOMETRY,YGFL,1,ICEND,GMV(1,1,YT0%MT,IBL),GFL(1,1,1,IBL))
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  CALL GSTATS(1033,1)
ENDIF

IF(LWCOU)THEN
  NSTPW=1
  LLSTOP=.FALSE.
  LLWRRW=.FALSE.
  CALL WVCOUPLE(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YREWCOU,YDMODEL%YRML_GCONF%YRRIP%TSTEP,YDMODEL%YRML_GCONF%YRRIP%NSTOP,NSTPW,LLSTOP,LLWRRW)
ENDIF

!     ------------------------------------------------------------------
!*       9.    LOG DISPLAY
!              -----------

CALL USER_CLOCK(PTOTAL_CP=ZT2)
ZMDLTIME=REAL(NSTEP,KIND=JPRB)*YDMODEL%YRML_GCONF%YRRIP%TSTEP+0.5_JPRB
CALL GET_ENVIRONMENT_VARIABLE('EC_DATE_AND_TIME', CLENV)
! EC_DATE_AND_TIME =  0 : no date nor time
! EC_DATE_AND_TIME =  1 : time only
! EC_DATE_AND_TIME = -1 : date only
! EC_DATE_AND_TIME =  any other value : date and time
LLTIMER = (CLENV /= '0').AND.(CLENV /= '-1')
LLDATER = (CLENV /= '0').AND.(CLENV /= '1')
CALL LOGDIS(NSTEP,ZMDLTIME,ZCT,ZT2,LLTIMER,LLDATER)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPO_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE STEPO_OOPS
