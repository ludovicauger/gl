SUBROUTINE TRANSDIRHAD(YDGEOMETRY,YDGFL,YDGMV,CDCONF, YDSP)

!**** *TRANSDIRHAD * - Direct transforms adjoint

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!     Explicit arguments :
!     --------------------
!        CDCONF     - configuration of work
!                     possible values: A, G or U

!     Externals.
!     ----------
!     TRANSDIR_MDLAD - transforms for the model   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
CHARACTER(LEN=1),INTENT(IN)  :: CDCONF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "transdir_mdlad.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIRHAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL TRANSDIR_MDLAD(YDGEOMETRY,YDGFL,YDGMV,CDCONF, YDSP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIRHAD',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSDIRHAD
