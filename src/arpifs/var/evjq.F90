SUBROUTINE EVJQ

!     Purpose.
!     --------
!       Compute Jq (TL and AD).

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 22-Aug-2005
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMVAR  , ONLY: NUPTRA
USE YOMJQ   , ONLY: FJQCOST, GPJQMODERR, GPJQMODER5
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NDIM_MODERR, SPMODERR, NPRTMODERR
USE CONTROL_VECTORS
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(CONTROL_VECTOR) :: YLCV
INTEGER(KIND=JPIM) :: jj,ii,il
LOGICAL :: llf=.false.
LOGICAL :: llevs=.false.
REAL(KIND=JPRB) :: zjb, zjt, zjl, zjp, zjs
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "grid2spec.intfb.h"
#include "sqrtq.intfb.h"
#include "sqrtqad.intfb.h"
#include "grid2specad.intfb.h"
#include "gridpoint_norm.intfb.h"
#include "abor1.intfb.h"
#include "prt_ctlvec_max.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EVJQ',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=1) CALL ABOR1('EVJQ: Error NTYPE_MODERR')
CALL ALLOCATE_CTLVEC(YLCV,KPARAM=0,LDINIT=llf,LDTOVS=llf,LDLAM=llf)

ii=0
il=SPMODERR%nspsizel
DO jj=1,NDIM_MODERR

! GPJQMODERR contains M(x_{i-1})-x_i
  IF (NPRTMODERR>=1) CALL GRIDPOINT_NORM(GPJQMODERR(jj),'EVJQ GPJQ',llevs)

! Add nonlinear trajectory if needed
  IF (NUPTRA>0) THEN
    CALL SELF_ADD(GPJQMODERR(jj),GPJQMODER5(jj))
    IF (NPRTMODERR>=1) CALL GRIDPOINT_NORM(GPJQMODERR(jj),'EVJQ GPJQ+FG',llevs)
  ENDIF

! Compute eta_i = Q^{-1/2}*[M(x_{i-1})-x_i]
  CALL GRID2SPEC(GPJQMODERR(jj),SPMODERR)
  CALL SQRTQ(SPMODERR)

! Save for Jq computation
  YLCV%MODERR(ii+1:ii+il)=SPMODERR
  CALL SPECTRAL_NORM(SPMODERR,'EVJQ')
  zjb=DOT_PRODUCT(SPMODERR,SPMODERR,.true.)
  write(nulout,*)'EVJQ: Jq',jj,'=',zjb

  GPJQMODERR(jj)=0.0_JPRB
! Compute dJq/deta_i = 2.0 * Q^{-1} * [M(x_{i-1})-x_i]
  CALL SELF_MUL(SPMODERR,2.0_JPRB)
  CALL SQRTQAD(SPMODERR)
  CALL SPECTRAL_NORM(SPMODERR,'EVJQ AD')
  CALL GRID2SPECAD(GPJQMODERR(jj),SPMODERR)
  IF (NPRTMODERR>=1) CALL GRIDPOINT_NORM(GPJQMODERR(jj),'EVJQ out',llevs)

  ii=ii+il
ENDDO
IF (ii/=SIZE(YLCV%MODERR)) CALL ABOR1('EVJQ: Error size model error')

IF (NPRTMODERR>=1) CALL PRT_CTLVEC_MAX(YLCV,'EVJQ')

! Compute Jq
CALL CTLVEC_SQNORM(YLCV, zjb, FJQCOST, zjt, zjl, zjp, zjs)
write(nulout,*)'EVJQ: Jq=',FJQCOST

CALL DEALLOCATE_CTLVEC(YLCV)

IF (LHOOK) CALL DR_HOOK('EVJQ',1,ZHOOK_HANDLE)
END SUBROUTINE EVJQ
