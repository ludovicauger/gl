      subroutine bfgs (pin,pout,psy,kpdim,kp,kip,pscale,ldmpcgl)

!-----------------------------------------------------------------------

!   *BFGS*   - Applies the BFGS matrix

!   Purpose
!   -------
!        Applies the BFGS preconditioner matrix. Called by the
!        preconditioned CG routine PCGBFGS.

!   Interface
!   ---------
!        CALL BFGS (pin,pout,psy,kpdim,kp,kip,pscale)
!
!   Explicit Arguments
!   ------------------
!                       pin  - input vector.
!                       pout - output vector.
!                       psy  - circular array holding s and y vectors.
!                       kpdim - the first dimension of psy.
!                       kp    - the number of (s,y) pairs.
!                       kip   - the index of the latest pair in psy.
!                       pscale - the Oren-Spedicato factor.
!                       ldmpgcl - chooses inner matrix.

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

!-----------------------------------------------------------------------

      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE

      INTEGER,                   INTENT(in)  :: kp,kip,kpdim
      REAL,                      INTENT(in)  :: pscale
      LOGICAL,                   INTENT(in)  :: ldmpcgl
      TYPE (distributed_vector), INTENT(in)  :: pin
      TYPE (distributed_vector), INTENT(in), DIMENSION(kpdim,2) :: psy
      TYPE (distributed_vector), INTENT(out) :: pout

      REAL    :: zr
      INTEGER :: i,j
      REAL, DIMENSION(kp) :: zalpha

      pout%local(:) = pin%local(:)

      i=kip
      do j=kp,1,-1
        zr = DOT_PRODUCT(psy(i,1),pout)
        pout%local(:) = pout%local(:) - zr*psy(i,2)%local(:)
        zalpha(j) = zr
        i=i-1
        if (i.eq.0) i=kpdim
      enddo

      if (ldmpcgl) then
        call precond (pout%global_length,pout,-1)
      else
        pout%local(:) = pscale*pout%local(:)
      endif

      do j=1,kp
        i = 1+mod(i,kpdim)
        zr = zalpha(j)-DOT_PRODUCT(pout,psy(i,2))
        pout%local(:) = pout%local(:) + zr*psy(i,1)%local(:)
      enddo

      RETURN
      END SUBROUTINE bfgs
