SUBROUTINE BFGS (YD_PIN,YD_POUT,YD_PSY,KPDIM,KP,KIP)

!-----------------------------------------------------------------------

!   *BFGS*   - Applies the BFGS matrix

!   Purpose
!   -------
!        Applies the BFGS preconditioner matrix. Called by the
!        preconditioned CG routine PCGBFGS.

!   Interface
!   ---------
!        CALL BFGS (pin,pout,psy,kpdim,kp,kip)

!   Explicit Arguments
!   ------------------
!                       pin  - input vector.
!                       pout - output vector.
!                       psy  - circular array holding s and y vectors.
!                       kpdim - the first dimension of psy.
!                       kp    - the number of (s,y) pairs.
!                       kip   - the index of the latest pair in psy.

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See Nocedal, J., 1980 "Updataing quasi-Newton matrices with
!            limited storage", Maths of Computation, 1980, vol 35,
!            no 151, pp773-782

!     Externals.
!     ----------
!          DISTRIBUTED_VECTORS_MIX

!     Reference.
!     ----------
!     See documentation

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-11-14
!        02-08-08 Y.Tremolet   Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 cleaning AL29
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE CONTROL_VECTORS_MOD
USE YOMVAR, ONLY : LMPCGL

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPDIM
INTEGER(KIND=JPIM),INTENT(IN)    :: KP
INTEGER(KIND=JPIM),INTENT(IN)    :: KIP
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PIN 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_POUT 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PSY(KPDIM,2) 
REAL(KIND=JPRB)    :: ZR
INTEGER(KIND=JPIM) :: I,J
REAL(KIND=JPRB), DIMENSION(KP) :: ZALPHA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "precond.intfb.h"

IF (LHOOK) CALL DR_HOOK('BFGS',0,ZHOOK_HANDLE)
YD_POUT = YD_PIN

I=KIP
DO J=KP,1,-1
  ZR = DOT_PRODUCT(YD_PSY(I,1),YD_POUT)
  YD_POUT%DATA = YD_POUT%DATA - ZR * YD_PSY(I,2)%DATA
  ZALPHA(J) = ZR
  I=I-1
  IF (I == 0) I=KPDIM
ENDDO

IF (LMPCGL) THEN
  CALL PRECOND(YD_POUT,-1)
ENDIF

DO J=1,KP
  I = 1+MOD(I,KPDIM)
  ZR = ZALPHA(J)-DOT_PRODUCT(YD_POUT,YD_PSY(I,2))
  YD_POUT%DATA = YD_POUT%DATA + ZR * YD_PSY(I,1)%DATA
ENDDO

IF (LHOOK) CALL DR_HOOK('BFGS',1,ZHOOK_HANDLE)
END SUBROUTINE BFGS
