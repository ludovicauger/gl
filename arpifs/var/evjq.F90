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
USE YOMJQ   , ONLY: FJQCOST, SPJQMODERR, SPJQMODER5, LQEQB
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NDIM_MODERR, NPRTMODERR
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(CONTROL_VECTOR) :: YLCV
INTEGER(KIND=JPIM) :: jj,ii,il
LOGICAL :: llf=.false.
REAL(KIND=JPRB) :: zjb, zjt, zjl, zjp, zjs
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sqrtq.intfb.h"
#include "sqrtqad.intfb.h"
#include "abor1.intfb.h"
#include "prt_ctlvec_max.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EVJQ',0,ZHOOK_HANDLE)

IF (NTYPE_MODERR/=1) CALL ABOR1('EVJQ: Error NTYPE_MODERR')
CALL ALLOCATE_CTLVEC(YLCV,KPARAM=0,LDINIT=llf,LDTOVS=llf,LDLAM=llf)

ii=0
DO jj=1,NDIM_MODERR

! SPJQMODERR contains M(x_{i-1})-x_i
  IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ SPJQ')

! Add nonlinear trajectory if needed
  IF (NUPTRA>0) THEN
    CALL SELF_ADD(SPJQMODERR(jj),SPJQMODER5(jj))
    IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ SPJQ+FG')
  ENDIF

! Compute eta_i = Q^{-1/2}*[M(x_{i-1})-x_i]
  IF (LQEQB) CALL ABOR1('EVJQ: Q=B not available')
  CALL SQRTQ(SPJQMODERR(jj))

! Save for Jq computation
  il=SPJQMODERR(jj)%nspsizel
  YLCV%MODERR(ii+1:ii+il)=SPJQMODERR(jj)
  CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ')
  zjb=DOT_PRODUCT(SPJQMODERR(jj),SPJQMODERR(jj),.true.)
  write(nulout,*)'EVJQ: Jq',jj,'=',zjb

! Compute dJq/deta_i = 2.0 * Q^{-1} * [M(x_{i-1})-x_i]
  CALL SELF_MUL(SPJQMODERR(jj),2.0_JPRB)
  CALL SQRTQAD(SPJQMODERR(jj))
  CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ AD')
  IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ out')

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
