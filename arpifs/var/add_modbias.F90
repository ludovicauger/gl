SUBROUTINE ADD_MODBIAS(KLEN,KBLK,KGLO,PB1,YDGPERR)

!     Author.
!     ------
!        Y.Tremolet

!     Modifications.
!     -------------
!        Original   : 28-Jul-2005
!    -------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMMP   , ONLY: NASLB1
USE YOMSC2  , ONLY: NFLDOBB1
USE YOMMODEL_ERROR, ONLY: NTYPE_MODERR
USE GRIDPOINT_FIELDS_MIX

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KLEN,KBLK,KGLO
REAL(KIND=JPRB), INTENT(INOUT) :: PB1(NASLB1,NFLDOBB1) 
TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGPERR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "add_modbias_tl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD_MODBIAS',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=3) CALL ABOR1('ADD_MODBIAS: Error model error type')

CALL ADD_MODBIAS_TL(KLEN,KBLK,KGLO,PB1,YDGPERR)

IF (LHOOK) CALL DR_HOOK('ADD_MODBIAS',1,ZHOOK_HANDLE)
END SUBROUTINE ADD_MODBIAS
