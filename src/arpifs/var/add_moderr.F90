SUBROUTINE ADD_MODERR(YDSPERR,YDGPERR)

!     Purpose.
!     --------
!       Add model error to model state.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 05-Jul-2006
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE GRIDPOINT_FIELDS_MIX
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE

TYPE(SPECTRAL_FIELD),  INTENT(IN) :: YDSPERR
TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGPERR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "add_moderr_tl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD_MODERR',0,ZHOOK_HANDLE)

CALL ADD_MODERR_TL(YDSPERR,YDGPERR)

IF (LHOOK) CALL DR_HOOK('ADD_MODERR',1,ZHOOK_HANDLE)
END SUBROUTINE ADD_MODERR
