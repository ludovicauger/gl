SUBROUTINE TRANSDIRHAD(CDCONF, YDSP)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE
CHARACTER(LEN=1),INTENT(IN)  :: CDCONF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "transdir_mdlad.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIRHAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL TRANSDIR_MDLAD(CDCONF, YDSP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIRHAD',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSDIRHAD
