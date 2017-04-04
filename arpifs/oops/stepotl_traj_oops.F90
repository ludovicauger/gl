SUBROUTINE STEPOTL_TRAJ_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,PTRAJEC_OOPS,CDCONF)

!**** *STEPOTL_TRAJ_OOPS*  - Controls tangent linear integration at lowest level

!     Purpose.
!     --------
!     Controls the tangent linear integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOTL_TRAJ_OOPS(CDCONF)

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
USE ELBC0A_MOD         , ONLY : NECRIPL, NECOTL
USE ELBC0B_MOD         , ONLY : YRELBC0B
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
#include "ecoupl1.intfb.h"
#include "espcm.intfb.h"
#include "etransdirh.intfb.h"
#include "etransinvh.intfb.h"
#include "iopack.intfb.h"
#include "opdis.intfb.h"
#include "scan2mtl_oops.intfb.h"
#include "spcm.intfb.h"
#include "spc2m.intfb.h"
#include "transdirh.intfb.h"
#include "transinvh.intfb.h"
#include "ctvtottl.intfb.h"
#include "gp_model_tl_oops.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm_gmv.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "suaersn.intfb.h"
#include "suclopn.intfb.h"
#include "suswn.intfb.h"


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPOTL_TRAJ_OOPS',0,ZHOOK_HANDLE)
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

YDMODEL%YRML_PHY_SLIN%YREPHLI%LPHYLIN=.TRUE.
        IF (YDMODEL%YRML_PHY_SLIN%YRPHNC%LERADSW2 .AND. YDMODEL%YRML_PHY_RAD%YRERAD%NSW > 2) THEN
!       use only 2 spectral intervals for linearized sw
          WRITE(NULOUT,*) 'USING 2 SPEC.INTERVALS FOR LINEARIZED SW'
          YDMODEL%YRML_PHY_RAD%YRERAD%NSW=2
          CALL SUSWN(YDMODEL%YRML_PHY_RAD%YRERAD,YDMODEL%YRML_PHY_RAD%YRERAD%NTSW,YDMODEL%YRML_PHY_RAD%YRERAD%NSW)
          CALL SUCLOPN(YDMODEL%YRML_PHY_RAD%YRERAD,YDMODEL%YRML_PHY_RAD%YRERAD%NTSW,YDMODEL%YRML_PHY_RAD%YRERAD%NSW,&
 &                     YDGEOMETRY%YRDIMV%NFLEVG)
          CALL SUAERSN (YDMODEL%YRML_PHY_RAD%YRERAD%NTSW, YDMODEL%YRML_PHY_RAD%YRERAD%NSW)
        ENDIF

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
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL_TRAJ_OOPS '',A9)') NSTEP,CDCONF
ENDIF
CALL GSTATS(1889,1)
WRITE(NULOUT,*)'SPECTRAL NORM Beginning of STEPOTL'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSPEC)
WRITE(NULOUT,*)'GP NORM Beginning of STEPOTL'
CALL GPNORM_GMV(YDGEOMETRY,YDFIELDS%YRGMV)
CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF%YGFL)

IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOTL_TRAJ_OOPS ',ZCT,ZVT,ZWT,RSTART,RTIMEF,NSTEP)
ENDIF

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  CALL ABOR1("STEPOTL_TRAJ_OOPS not coded for LELAM")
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

YDMODEL%YRML_PHY_SLIN%YREPHLI%LPHYLIN=.FALSE.
YDMODEL%YRML_PHY_RAD%YRERAD%NSW=6

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPOTL_TRAJ_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE STEPOTL_TRAJ_OOPS

