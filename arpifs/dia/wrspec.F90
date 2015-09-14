SUBROUTINE WRSPEC(YDDIMV,YDSPEC)

!**** *WRSPEC*  - write out spectral arrays

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      M.Hamrud *ECMWF*
!      Original : 93-11-18

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPASAVE
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=),&
                              & ALLOCATE_SPEC, ALLOCATED_SPEC
IMPLICIT NONE
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSPEC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "euvcopy.intfb.h"

!     ------------------------------------------------------------------
 
IF (LHOOK) CALL DR_HOOK('WRSPEC',0,ZHOOK_HANDLE)

!*       3.    COPY SPECTRAL DATA
!              ------------------

IF (.NOT.ALLOCATED_SPEC(SPASAVE)) THEN
  CALL ALLOCATE_SPEC(SPASAVE, YDSPEC)
ENDIF
SPASAVE = YDSPEC

!*       4.    COPY ALADIN MEAN WIND
!              ---------------------

IF (LELAM) THEN
  CALL EUVCOPY(YDDIMV,.FALSE.)
ENDIF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRSPEC',1,ZHOOK_HANDLE)
END SUBROUTINE WRSPEC
