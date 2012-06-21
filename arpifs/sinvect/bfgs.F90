subroutine bfgs (pin,pout,psy,kpdim,kp,kip)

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
!          YOM_DISTRIBUTED_VECTORS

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
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE CONTROL_VECTORS
USE YOMVAR, ONLY : LMPCGL

IMPLICIT NONE

INTEGER_M,            INTENT(in)  :: kp,kip,kpdim
TYPE(control_vector), INTENT(in)  :: pin
TYPE(control_vector), INTENT(in), DIMENSION(kpdim,2) :: psy
TYPE(control_vector), INTENT(inout) :: pout

REAL_B    :: zr
INTEGER_M :: i,j
REAL_B, DIMENSION(kp) :: zalpha

pout = pin

i=kip
do j=kp,1,-1
  zr = DOT_PRODUCT(psy(i,1),pout)
  pout%data = pout%data - zr * psy(i,2)%data
  zalpha(j) = zr
  i=i-1
  if (i == 0) i=kpdim
enddo

if (lmpcgl) then
  call precond(pout,-1)
endif

do j=1,kp
  i = 1+mod(i,kpdim)
  zr = zalpha(j)-DOT_PRODUCT(pout,psy(i,2))
  pout%data = pout%data + zr * psy(i,1)%data
enddo

RETURN
END SUBROUTINE bfgs
