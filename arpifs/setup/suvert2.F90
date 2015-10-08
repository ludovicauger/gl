SUBROUTINE SUVERT2(YDDIMV)

!**** *SUVERT2*  - Routine to initialize vertical coordinate
!                  Simplified version of SUVERT for 2D models and more generally
!                  for all configurations using NIOLEVG=NFLEVG=1.

!     Purpose.
!     --------
!           Initialize the hybrid-cordinate system of the model in 2D models.

!**   Interface.
!     ----------

!     *CALL* SUVERT2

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
!      K. Yessad (July 2012) after SUVERT

!     Modifications.
!     --------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!-------------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMVERT  , ONLY : YRVAB, YRVETA   
USE YOMVV1   , ONLY : DVALH, DVBH

!-------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERT2',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NIOLEVG=>YDDIMV%NIOLEVG)
!     ------------------------------------------------------------------

IF (NIOLEVG /= 1 .OR. NFLEVG /= 1) THEN
  CALL ABOR1('SUVERT2 may be called only if NIOLEVG=1 and NFLEVG=1.')
ENDIF

! * fill DVALH and DVBH.
DVALH(0)=0.0_JPRB
DVALH(1)=0.0_JPRB
DVBH(0)=0.0_JPRB
DVBH(1)=1.0_JPRB

! * fill YRVETA.
YRVETA%VETAF(0)=0._JPRB
YRVETA%VETAF(1)=0.5_JPRB
YRVETA%VETAF(2)=1.0_JPRB
YRVETA%VETAH(0)=0._JPRB
YRVETA%VETAH(1)=1.0_JPRB

! * fill YRVAB (attributes VC, VDELA, VDELB, VAF, VBF are not used in this case).
YRVAB%VAH(0)=0._JPRB
YRVAB%VAH(1)=0._JPRB
YRVAB%VALH(0)=0._JPRB
YRVAB%VALH(1)=0._JPRB
YRVAB%VBH(0)=0._JPRB
YRVAB%VBH(1)=1._JPRB

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERT2',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERT2
