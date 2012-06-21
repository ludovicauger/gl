SUBROUTINE ADDMODERRAD

!     Purpose.
!     --------
!       Adjoint of model error forcing.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 2003-01-22
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write
!        Y.Tremolet    10-Jul-2004 Time dependant model error
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMCT3  , ONLY: NSTEP
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NCOMP_MODERR, FACTERR, &
                     & SPMODERR, GPMODERR

IMPLICIT NONE

INTEGER(KIND=JPIM) :: jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "addforcingad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDMODERRAD',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR<2) CALL ABOR1('ADDMODERRAD: Error NTYPE_MODERR')

DO jj=NCOMP_MODERR,1,-1
  IF (FACTERR(jj,NSTEP)/=0.0_JPRB) &
    & CALL ADDFORCINGAD(FACTERR(jj,NSTEP),SPMODERR(jj),GPMODERR(jj))
ENDDO

IF (LHOOK) CALL DR_HOOK('ADDMODERRAD',1,ZHOOK_HANDLE)
END SUBROUTINE ADDMODERRAD
