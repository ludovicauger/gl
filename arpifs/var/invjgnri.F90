subroutine invjgnri (px,prhs,keq,kmaxiter,pgreduc)

!-----------------------------------------------------------------------

!  *INVJGNRI* - Inverts STEPO('0AA00XAG0')

!  Purpose
!  -------
!      To invert the multiplication by the background errors.
!      This is needed because spectral aliasing means that
!      STEPO('0AA00GAG0') is only an approximate inverse.

!  Interface
!  ---------
!      CALL invjgnri (px,prhs,keq,kmaxiter,pgreduc)

!  Explicit Arguments
!   ------------------
!            px      = first guess at solution
!            prhs    = right hand sides
!            keq     = dimension of the problem
!            kmaxiter = maximum number of iterations to be performed
!            pgreduc = required reduction in residual norm

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See "Lecture Notes on Iterative Methods" Henk A. Van der Vorst

!     Externals.
!     ----------
!          YOM_DISTRIBUTED_VECTORS
!          CAIN
!          CAININ
!          STEPO
!          ABOR1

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

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCAIN  , ONLY : CAIN, CAININ
USE YOMCVA   , ONLY : SCALPSQRT_DV
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


REAL_B,    INTENT(in)                    :: pgreduc
REAL_B,    INTENT(inout), DIMENSION(keq) :: prhs
REAL_B,    INTENT(out),   DIMENSION(keq) :: px
INTEGER_M, INTENT(in)                    :: kmaxiter,keq

INTEGER_M                              :: iter
REAL_B                                 :: zalpha,zeps,zdelta,zrok
TYPE (distributed_vector)              :: zx,zrhs,zp,zq,zr,zs

if (DOT_PRODUCT (prhs,prhs)  ==  _ZERO_) then
  px(:) = _ZERO_
  RETURN
endif

call ALLOCATE_VECTOR (zx,keq)
call ALLOCATE_VECTOR (zrhs,keq)
call ALLOCATE_VECTOR (zp,keq)
call ALLOCATE_VECTOR (zq,keq)
call ALLOCATE_VECTOR (zr,keq)
call ALLOCATE_VECTOR (zs,keq)

! switch to a Euclidean space

zrhs = prhs(:)
zrhs%local(:) = zrhs%local(:) * SCALPSQRT_DV%local(:)

! initial guess

call CAIN (prhs)
call STEPO('0AA00GAG0')
call CAININ (zx)
zr%local(:) = zx%local(:)
zx%local(:) = zx%local(:) * SCALPSQRT_DV%local(:)

! initial residual, etc.

call CAIN (zr)
call STEPO('0AA00XAG0')
call CAININ (zr)
zr%local(:) = zrhs%local(:) - zr%local(:) * SCALPSQRT_DV%local(:)

WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
  zp%local(:) = zr%local(:) / SCALPSQRT_DV%local(:)
ELSEWHERE
  zp%local(:) = _ZERO_
ENDWHERE
call CAIN (zp)
call STEPO('0AA00GAG0')
call CAININ (zp)
zp%local(:) = zp%local(:) * SCALPSQRT_DV%local(:)
zs = zp

zeps = DOT_PRODUCT (zr,zs)

write (NULOUT,*) 'invjgnri: initial residual=',zeps
zrok = pgreduc*pgreduc*zeps

iter=1
iter_loop: DO
  WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
    zq%local(:) = zp%local(:) / SCALPSQRT_DV%local(:)
  ELSEWHERE
    zq%local(:) = _ZERO_
  ENDWHERE
  call CAIN (zq)
  call STEPO('0AA00XAG0')
  call CAININ (zq)
  zq%local(:) = zq%local(:) * SCALPSQRT_DV%local(:)

  zalpha = zeps / DOT_PRODUCT(zp,zq)

  zx = zx + zalpha*zp
  zr = zr - zalpha*zq

  zdelta = zeps
  WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
    zs%local(:) = zr%local(:) / SCALPSQRT_DV%local(:)
  ELSEWHERE
    zs%local(:) = _ZERO_ 
  ENDWHERE
  call CAIN (zs)
  call STEPO('0AA00GAG0')
  call CAININ (zs)
  zs%local(:) = zs%local(:) * SCALPSQRT_DV%local(:)

  zeps = DOT_PRODUCT (zr,zs)

  if (zeps <= zrok) then
    EXIT iter_loop
  else if (iter >= kmaxiter) then
    write (NULOUT,*) 'invjgnri: WARNING - reached iteration limit'
    EXIT iter_loop
  endif

  zp = zs + (zeps/zdelta)*zp

  iter = iter+1
ENDDO iter_loop

write (NULOUT,*) 'invjgnri: final residual=',zeps, ' after ',iter,&
                 &' iterations'

WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
  zx%local(:) = zx%local(:) / SCALPSQRT_DV%local(:)
ELSEWHERE
  zx%local(:) = _ZERO_
ENDWHERE

px(:) = zx

call DEALLOCATE_VECTOR (zx)
call DEALLOCATE_VECTOR (zrhs)
call DEALLOCATE_VECTOR (zp)
call DEALLOCATE_VECTOR (zq)
call DEALLOCATE_VECTOR (zr)
call DEALLOCATE_VECTOR (zs)

RETURN
END SUBROUTINE invjgnri
