SUBROUTINE ADDMODERR

!     Purpose.
!     --------
!       Add model error forcing.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 10-Jul-2004
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMCT3  , ONLY: NSTEP
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NCOMP_MODERR, LINIERRBG, FACTERR, &
                     & SPMODERR, GPMODERR, SPINIERR, GPINIERR, FACTINI

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "addforcing.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDMODERR',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR<2) CALL ABOR1('ADDMODERR: Error NTYPE_MODERR')

IF (LINIERRBG) THEN
  IF (FACTINI(NSTEP)/=0.0_JPRB) &
    & CALL ADDFORCING(FACTINI(NSTEP),SPINIERR,GPINIERR)
ENDIF

DO jj=1,NCOMP_MODERR
  IF (FACTERR(jj,NSTEP)/=0.0_JPRB) &
    & CALL ADDFORCING(FACTERR(jj,NSTEP),SPMODERR(jj),GPMODERR(jj))
ENDDO

IF (LHOOK) CALL DR_HOOK('ADDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE ADDMODERR
