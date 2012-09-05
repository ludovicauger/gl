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
!        Elias Holm    08-10-20  Interface cvar3/ad includes gridpoint
!                                fields.
!     ------------------------------------------------------------------
!        G. Radnoti: 2006/12/15: Q=B implementation
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NUPTRA
USE YOMJQ    , ONLY : FJQCOST, SPJQMODERR, SPJQMODER5
USE YOMJG    , ONLY : JB_STRUCT
USE YOMMODERR, ONLY : NTYPE_MODERR, NDIM_MODERR, NPRTMODERR, SPCTLMODERR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), DOT_PRODUCT, SELF_ADD, SELF_MUL, SPECTRAL_NORM
USE CONTROL_VECTORS
IMPLICIT NONE

TYPE(CONTROL_VECTOR) :: YLCV
INTEGER(KIND=JPIM) :: jj,ii,il
LOGICAL :: llf=.false.
LOGICAL :: LLSPFCE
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
LLSPFCE=JB_STRUCT%CONFIG%LSPFCE
JB_STRUCT%CONFIG%LSPFCE=.TRUE.
DO jj=1,NDIM_MODERR

! SPJQMODERR contains M(x_{i-1})-x_i
  IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ SPJQ')
! Add nonlinear trajectory if needed
  IF (NUPTRA>0) THEN
    CALL SELF_ADD(SPJQMODERR(jj),SPJQMODER5(jj))
    IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ SPJQ+FG')
  ENDIF
! Compute eta_i = Q^{-1/2}*[M(x_{i-1})-x_i]
  il=SPJQMODERR(jj)%nspsizel
  IF (SPCTLMODERR%nspsizel /= il) CALL ABOR1('EVJQ: Error SPCTLMODERR')
  SPCTLMODERR=SPJQMODERR(jj)
  CALL SQRTQ(SPCTLMODERR)
! Save for Jq computation
  YLCV%MODERR(ii+1:ii+il)=SPCTLMODERR
  zjb=DOT_PRODUCT(SPCTLMODERR,SPCTLMODERR,.true.)
  write(nulout,*)'EVJQ: Jq',jj,'=',zjb

! Compute dJq/deta_i = 2.0 * Q^{-1} * [M(x_{i-1})-x_i]
  CALL SELF_MUL(SPCTLMODERR,2.0_JPRB)
  write(nulout,*) 'JQ norm in spectral space after CVAR3 + SELF_MUL:'
  CALL SPECTRAL_NORM(SPCTLMODERR,'EVJQ')
  CALL SQRTQAD(SPCTLMODERR)
  SPJQMODERR(jj)=SPCTLMODERR
  write(nulout,*) 'JQ norm in spectral space after CVAR3AD:'
  CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ AD')
  IF (NPRTMODERR>=1) CALL SPECTRAL_NORM(SPJQMODERR(jj),'EVJQ out')

  ii=ii+il
ENDDO
JB_STRUCT%CONFIG%LSPFCE=LLSPFCE
IF (ii/=SIZE(YLCV%MODERR)) CALL ABOR1('EVJQ: Error size model error')

IF (NPRTMODERR>=1) CALL PRT_CTLVEC_MAX(YLCV,'EVJQ')

! Compute Jq
CALL CTLVEC_SQNORM(YLCV, zjb, FJQCOST, zjt, zjl, zjp, zjs)
write(nulout,*)'EVJQ: Jq=',FJQCOST

CALL DEALLOCATE_CTLVEC(YLCV)
IF (LHOOK) CALL DR_HOOK('EVJQ',1,ZHOOK_HANDLE)
END SUBROUTINE EVJQ
