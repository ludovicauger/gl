SUBROUTINE SUINTERPOLATOR

!**** *SUVERT*  - Routine to initialize vertical interpolator

!     Purpose.
!     --------
!           Initialize vertical interpolator

!**   Interface.
!     ----------

!     *CALL* SUINTERPOLATOR
!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        see the modules used above.

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Tomas Wilhelmsson from SUVERT.
!      Original : 2013-08-22

!     Modifications.
!     --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCT0   , ONLY : NPRINTLEV, LSLAG, LNHDYN, LRPLANE
USE YOMMP0   , ONLY : LOUTPUT
USE YOMDYNA  , ONLY : LVSPLIP, LGWADV

!-------------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL :: LLVSPLIP,LLVCUICO,LLVCUICOH,LLNVAUTF,LLNVAUTH,LLVERBOSE,LLEQMER
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvsleta.intfb.h"
#include "suvsplip.intfb.h"
#include "suhslmer.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NDGSAH=>YRDIM%NDGSAH, NDGENH=>YRDIM%NDGENH, NDGSUR=>YRDIM%NDGSUR)
IF (LHOOK) CALL DR_HOOK('SUINTERPOLATOR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*            1. SET UP VERTICAL INTERPOLATOR.
!             --------------------------------

! values of these keys must be updated according to the current use of vertical interpolations.
LLVSPLIP=LSLAG.AND.LVSPLIP            ! spline vertical interpolations
LLVCUICO=LSLAG                        ! cubic interpolations for full level quantities
LLVCUICOH=LSLAG.AND.LNHDYN.AND.LGWADV ! cubic interpolations for half level quantities
LLNVAUTF=LSLAG                        ! any vertical interpolation for full level quantities
LLNVAUTH=LSLAG.AND.LNHDYN.AND.LGWADV  ! any vertical interpolation for half level quantities

IF (NFLEVG > 1) THEN
  ! * externalisable part of interpolator: computes RVSPTRI, RVSPC, RFVV.
  IF (LLVSPLIP) THEN 
    CALL SUVSPLIP
  ENDIF

  ! * externalisable part of interpolator: attributes of YRVSLETA.
  LLVERBOSE=LOUTPUT.AND.NPRINTLEV >= 1
  CALL SUVSLETA(LLVCUICO,LLVCUICOH,LLNVAUTF,LLNVAUTH,LLVSPLIP,LLVERBOSE)
ENDIF ! NFLEVG

! * externalisable part of interpolator: intermediate quantities for meridian cubic interpolations.
IF (LRPLANE .OR. (NDGSUR>=2 .AND. .NOT.LRPLANE)) THEN
  LLEQMER=LRPLANE
  CALL SUHSLMER(NDGSAH,NDGENH,LLEQMER)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUINTERPOLATOR',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUINTERPOLATOR
