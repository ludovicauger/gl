SUBROUTINE RDSPEC(YDDIMV,LDKEEP, YDSPEC)

!**** *RDSPEC*  - read  spectral arrays

!        Explicit arguments : 
!        --------------------
!                  LDKEEP : If .T. then do not deallocate SPAxSAVE

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      M.Hamrud   *ECMWF*
!      Original : 93-11-18

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPASAVE
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=),&
                              & ALLOCATE_SPEC, ALLOCATED_SPEC, DEALLOCATE_SPEC
IMPLICIT NONE
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
LOGICAL             , INTENT(IN)    :: LDKEEP 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "euvcopy.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDSPEC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPECTRAL ARRAYS
!              ------------------------

IF (.NOT.ALLOCATED_SPEC(YDSPEC)) THEN
  CALL ALLOCATE_SPEC(YDSPEC, SPASAVE)
ENDIF

!*       4.    COPY  SPECTRAL DATA
!              -------------------

YDSPEC=SPASAVE
IF (.NOT.LDKEEP) CALL DEALLOCATE_SPEC(SPASAVE)

!     ------------------------------------------------------------------

!*       5.    COPY ALADIN MEAN WIND
!              ---------------------

IF (LELAM) THEN
  CALL EUVCOPY(YDDIMV,.TRUE.)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDSPEC',1,ZHOOK_HANDLE)
END SUBROUTINE RDSPEC
