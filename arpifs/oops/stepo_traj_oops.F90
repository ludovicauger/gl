SUBROUTINE STEPO_TRAJ_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,PTRAJEC_OOPS,CDCONF)

!**** *STEPO_TRAJ_OOPS*  - Controls integration job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE INTEGRATION

!**   Interface.
!     ----------
!        *CALL* *STEPO_TRAJ_OOPS(CDCONF)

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
!   J.Hague      : 08-2013  Abreiviated version of STEPO_TRAJ for OOPS
!   R. El Khatib 02-Oct-2014 gp_model allocating large arrays on heap or stack
!   K. Yessad (July 2014): Move some variables.
!     F. Vana  05-Mar-2015  Support for single precision
! End Modifications
!------------------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE PARKIND1     , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMLUN       , ONLY : NULOUT
USE YOMTIM       , ONLY : RSTART, RVSTART, RTIMEF
USE YOMCT0       , ONLY : NCONF, LR2D, LOPDIS, LOBS, LOBSC1, LOBSREF,&
  & LELAM, NOPT_MEMORY, LSPRT
USE YOMCT3       , ONLY : NSTEP
USE YOMECTAB     , ONLY : YECVAR
USE YOMVRTL      , ONLY : L131TL, LOBSTL
USE YOMSPSDT     , ONLY : YSPPT_CONFIG
USE YOMMP0       , ONLY : NPROC
USE YOMRLX       , ONLY : LRLXG
USE YOMTRAJ      , ONLY : TRAJEC
USE YOMTRAJ_OOPS , ONLY : TRAJ_TYPE_OOPS
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=) ,SPECTRAL_FIELD
USE MPL_MODULE, ONLY : MPL_ALLREDUCE

!      -----------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         , INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)          ,INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE_OOPS), INTENT(INOUT) :: PTRAJEC_OOPS
CHARACTER(LEN=9)    , INTENT(IN)    :: CDCONF

!      -----------------------------------------------------------
INTEGER(KIND=JPIM) :: IJUM
INTEGER(KIND=JPIM) :: JKGLO,ICEND,IBL
INTEGER(KIND=JPIM) :: IGPCOMP, JGFL

LOGICAL :: LLCALL_POSDDH
LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point YDFIELDS%YRGFL%GFL

REAL(KIND=JPRB) :: ZJUM
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT

LOGICAL :: LL_DFISTEP=.FALSE. ! defined and set to .FALSE. for calls to SCAN2M
                              ! GP_MODEL in pre-cycle CY41 (Stephane MARTINEZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: NORM_VAR

CHARACTER(LEN=1) :: CLCONF_TRANSDIR
!      -----------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "opdis.intfb.h"
#include "scan2m_oops.intfb.h"
! #include "relaxgp.intfb.h"
! #include "spcm.intfb.h"
#include "spnorm.intfb.h"
! #include "ctvtot.intfb.h"
! #include "gp_model_stack.intfb.h"
! #include "gp_model_heap_oops.intfb.h"
#include "gpnorm_gfl.intfb.h"
! #include "transdirh.intfb.h"
! #include "transinvh.intfb.h"

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('STEPO_TRAJ_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 &  YDSPEC=>YDFIELDS%YRSPEC, &
 & YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDDYN=>YDMODEL%YRML_DYN%YRDYN, &
 & YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YDLDDH=>YDMODEL%YRML_DIAG%YRLDDH,YGFL=>YDMODEL%YRML_GCONF%YGFL, &
 & YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & LVOR=>YDDIMF%LVOR, NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LFINDVSEP=>YDDYN%LFINDVSEP, NCURRENT_ITER=>YDDYN%NCURRENT_ITER, &
 & NVSEPC=>YDDYN%NVSEPC, NVSEPL=>YDDYN%NVSEPL, &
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

WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP '',I4)')NSTEP
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSPEC)
CALL GPNORM_GFL(YDGEOMETRY,YDGFL)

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
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO_TRAJ   '',A9)') NSTEP,CDCONF
ENDIF

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPO_TRAJ   ',ZCT,ZVT,ZWT,RSTART,RTIMEF,NSTEP)
ENDIF

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  CALL ABOR1("STEPO_TRAJ_OOPS Not Coded for LELAM=T")
ELSE
  LLCPL=.FALSE.
ENDIF

!     ------------------------------------------------------------------
!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF (CDCONF(3:7) /= '00000') THEN
!  IF (CDCONF(4:4) == '0') THEN

    CALL SCAN2M_OOPS(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL,CDCONF,LL_TST_GPGFL,LL_DFISTEP,YDSPEC,PTRAJEC_OOPS)

  IF (NPROC > 1) THEN
!Don't need to check for LFINDVSEP
    CALL MPL_ALLREDUCE(NVSEPC,'MAX',CDSTRING='STEPO:')
    CALL MPL_ALLREDUCE(NVSEPL,'MAX',CDSTRING='STEPO:')
  ENDIF

ENDIF  ! CDCONF(4:4) /= '0'

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPO_TRAJ_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE STEPO_TRAJ_OOPS
