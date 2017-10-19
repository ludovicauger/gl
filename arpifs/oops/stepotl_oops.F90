SUBROUTINE STEPOTL_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,PTRAJEC_OOPS,CDCONF)

!**** *STEPOTL_OOPS*  - Controls tangent linear integration at lowest level

!     Purpose.
!     --------
!     Controls the tangent linear integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOTL_OOPS(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF                (in)
!   1   : configuration of IOPACK        IO handling
!   2+3 : configuration of (E)TRANSINVH  inverse transforms
!   4   : configuration of SCAN2MTL      grid point computations   (under SCAN2M*)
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
!       Mats Hamrud and Philippe Courtier  *ECMWF*
!       Original    : 87-10-15

! Modifications
! -------------
!   O. Marsden  06-2016: Abbreviated version of STEPOTL for OOPS
!   K. Yessad (June 2017): Introduce NHQE model.
! End Modifications
!------------------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE PARKIND1           , ONLY : JPRD, JPIM, JPRB
USE YOMCT0             , ONLY : LR2D, NCONF, LOPDIS, LELAM,LSPRT
USE YOMDYNA            , ONLY : LRUBC
USE YOMCT3             , ONLY : NSTEP
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT
USE YOMTIM             , ONLY : RSTART, RVSTART, RTIMEF
USE YEMLBC_INIT         , ONLY : NECRIPL, NECOTL
USE YOMTRAJ_OOPS       , ONLY : TRAJ_TYPE_OOPS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!! olivier
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       , INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)         , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)          , INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)          , INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE_OOPS) , INTENT(INOUT) :: PTRAJEC_OOPS
CHARACTER(LEN=9)     , INTENT(IN)    :: CDCONF
!     ------------------------------------------------------------------
CHARACTER(LEN=1)   :: CLCONF_TRANSDIR
INTEGER(KIND=JPIM) :: ISPEC2, ISPEC2V
INTEGER(KIND=JPIM) :: IJUM
INTEGER(KIND=JPIM) :: JKGLO, JGFL, IBL, ICEND

LOGICAL :: LLESPCL      ! do spectral nudging in LAM models
LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point GFL
LOGICAL :: LL_DFISTEP
LOGICAL :: LLIAU        ! do IAU in LAM models

REAL(KIND=JPRB) :: ZJUM
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "opdis.intfb.h"
#include "scan2mtl_oops.intfb.h"
#include "spcm.intfb.h"
#include "transdirh.intfb.h"
#include "transinvh.intfb.h"
#include "ctvtottl.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm_gmv.intfb.h"
#include "gpnorm_gfl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPOTL_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDSPEC=>YDFIELDS%YRSPEC, &
 & YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, YDRIP=>YDMODEL%YRML_GCONF%YRRIP)

ASSOCIATE(NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP)
!     ------------------------------------------------------------------

!*       0.    VARIOUS INITIALIZATIONS
!              -----------------------

! Timestepping on grid-point GFL is done when both:
! - grid-point calculations are required
! - direct spectral transforms are required
LL_TST_GPGFL=(CDCONF(7:8) /= '00')
YDMODEL%YRML_PHY_RAD%YRERAD%NSW=2
YDMODEL%YRML_PHY_SLIN%YREPHLI%LPHYLIN=.TRUE.

CALL GSTATS(1889,0)
CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
IJUM=NINT(MAX(ZJUM/100._JPRB,1.0_JPRB))
IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0)THEN
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL_OOPS '',A9)') NSTEP,CDCONF
ENDIF
CALL GSTATS(1889,1)
WRITE(NULOUT,*)'SPECTRAL NORM Beginning of STEPOTL'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSPEC)
WRITE(NULOUT,*)'GP NORM Beginning of STEPOTL'
CALL GPNORM_GMV(YDGEOMETRY,YDFIELDS%YRGMV)
CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL)

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOTL_OOPS ',ZCT,ZVT,ZWT,RSTART,RTIMEF,NSTEP)
ENDIF

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  CALL ABOR1("STEPOTL_OOPS not coded for LELAM")
ELSE
  LLCPL=.FALSE.
ENDIF

IF (CDCONF(7:7)=='D') THEN
  LL_DFISTEP=.TRUE.
ELSE
  LL_DFISTEP=.FALSE.
ENDIF

!     ------------------------------------------------------------------
!*       3.    GRIDPOINT COMPUTATIONS.
!             ------------------------

!!IF(CDCONF(3:8) /= '000000') THEN
IF(CDCONF(3:7) /= '00000') THEN  !! changed in stepo_oops, is this necessary here?
  CALL SCAN2MTL_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CDCONF,LL_TST_GPGFL,LL_DFISTEP,PTRAJEC_OOPS)
ENDIF

!     ------------------------------------------------------------------
!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(7:8) /= '00')THEN
  IF (LLCPL) THEN
    CALL ABOR1("STEPOTL_OOPS not coded for LLCPL")
  ENDIF
  CALL TRANSDIRH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CDCONF(8:8),YDMODEL%YRML_GCONF%YRDIMF%NFTHER,YDSPEC)
ENDIF

!     ------------------------------------------------------------------
!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN

  IF (LR2D) CALL ABOR1("STEPOTL_OOPS not coded for LR2D")
  CALL SPCM(YDGEOMETRY,YDMODEL,CDCONF(9:9),YDSPEC,YDGMV)

ENDIF

!     ------------------------------------------------------------------
!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0')THEN
  CALL TRANSINVH(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,YDMODEL%YRML_DIAG,YDMODEL%YRML_GCONF, &
 &               YDMODEL%YRML_DYN%YRDYN%LRFRIC,YDMODEL%YRML_DYN%YRDYN%RKRF,CDCONF,YDSPEC,YDMTRAJ=YDMTRAJ)
ENDIF

!*       3.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T

! If LSPRT=.t. both Trajectory and model state contain Tv
IF (LSPRT) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,ICEND)
  DO JKGLO=1,YDGEM%NGPTOT,YDDIM%NPROMA
    ICEND=MIN(YDDIM%NPROMA,YDGEM%NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YDDIM%NPROMA+1
    CALL CTVTOTTL(YDGEOMETRY,YDMODEL%YRML_DYN%YRDYN,1,ICEND,&
     & YDGMV%GMV(:,:,YDGMV%YT0%MT,IBL),YDGFL%GFL(:,:,YDMODEL%YRML_GCONF%YGFL%YQ%MP,IBL),&
     & YDGMV5%GMV5(:,:,YDGMV5%YT5%MT,IBL),YDGFL5%GFL5(:,:,YDMODEL%YRML_GCONF%YGFL%YQ%MP5,IBL))
  ENDDO
!$OMP END PARALLEL DO
ENDIF

YDMODEL%YRML_PHY_RAD%YRERAD%NSW=6
YDMODEL%YRML_PHY_SLIN%YREPHLI%LPHYLIN=.FALSE.

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPOTL_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE STEPOTL_OOPS

