SUBROUTINE JQHCORIN(YDLAP,YDSPEC)

!     Purpose:
!     --------
!       Division of normalised model errors in
!       spectral space, for a given zonal wavenumber,
!       by SQRT of horizontal inverse correlation matrix.

!     Author.
!     -------
!       Y. Tremolet (based on JGHCORI)

!     Modifications.
!     --------------
!       Original 24-Oct-2003
!     ------------------------------------------------------------------

USE YOMLAP   , ONLY : TLAP
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJQ    , ONLY : ERRHCOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE
TYPE(TLAP)          , INTENT(IN)    :: YDLAP
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC 
INTEGER(KIND=JPIM) :: JL,JF,JS,JM,JN,IM,JIR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JQHCORIN',0,ZHOOK_HANDLE)
ASSOCIATE(MYMS=>YDLAP%MYMS)
DO JF=1,YDSPEC%NS2D
  JS=0
  DO JM=1,YDSPEC%NUMP
    IM=MYMS(JM)
    DO JN=IM,YDSPEC%NSMAX
      DO JIR=0,1
        JS=JS+1
        YDSPEC%SP2D(JS,JF)=YDSPEC%SP2D(JS,JF)/ERRHCOR%SP2D(JN,JF)
      ENDDO
    ENDDO
  ENDDO
  IF (JS/=YDSPEC%NSPEC2) CALL ABOR1('JQHCORIN: error js')
ENDDO

DO JF=1,YDSPEC%NS3D
  JS=0
  DO JM=1,YDSPEC%NUMP
    IM=MYMS(JM)
    DO JN=IM,YDSPEC%NSMAX
      DO JIR=0,1
        JS=JS+1
        DO JL=1,YDSPEC%NFLEVL
          YDSPEC%SP3D(JL,JS,JF)=YDSPEC%SP3D(JL,JS,JF)/ERRHCOR%SP3D(JL,JN,JF)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  IF (JS/=YDSPEC%NSPEC2) CALL ABOR1('JQHCORIN: error js')
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JQHCORIN',1,ZHOOK_HANDLE)
END SUBROUTINE JQHCORIN
