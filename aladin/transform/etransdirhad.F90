SUBROUTINE ETRANSDIRHAD(CDCONF, YDSP)

!**** *ETRANSDIRHAD * - Direct transforms adjoint. LAM model

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIRHAD(CDCONF)
!     ---------- 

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
!        O.Spaniel     Oct-2004 phasing for AL29
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE
CHARACTER(LEN=1),INTENT(IN)  :: CDCONF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
REAL(KIND=JPRB)              :: ZHOOK_HANDLE

#include "etransdir_mdlad.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRHAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL ETRANSDIR_MDLAD(CDCONF, YDSP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRHAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSDIRHAD
