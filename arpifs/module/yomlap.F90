MODULE YOMLAP

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Constants related to the Laplace space


!  NASN0(0:NSMAX)  : address in a spectral array of (n, m=0)
!  NASM0(0:NSMAX)  : address in a spectral array of (m, n=m)
!  NASM0G(0:NSMAX) : address in a global version of spectral array of (m, n=m)
!  NVALUE(NTPEC2)  : n value for each NSPEC2 spectral coeffient
!  MYMS(0:NUMP)    : actual wave numbers handled by this processor
!  NSPZERO(0:NSMAX): Index for the imaginary m=0 values
!  NSE0L(NUMP)     : Index array, used for example in Helmholtz operator and
!                    horizontal diffusion operator, to find the first element
!                    of the non-zero diagonals of these operators for each
!                    zonal wave number m. DM-local
!  RLAPDI(-1:NSMAX+2) :  eigen-values of the Laplace operator
!  RLAPIN(-1:NSMAX+2) :  eigen-values of its inverse

TYPE TYPE_LAP
  INTEGER(KIND=JPIM),POINTER:: NASN0(:)   => NULL()
  INTEGER(KIND=JPIM),POINTER:: NASM0(:)   => NULL()
  INTEGER(KIND=JPIM),POINTER:: NASM0G(:)  => NULL()
  INTEGER(KIND=JPIM),POINTER:: NVALUE(:)  => NULL()
  INTEGER(KIND=JPIM),POINTER:: MYMS(:)    => NULL()
  INTEGER(KIND=JPIM),POINTER:: NSPZERO(:) => NULL()
  INTEGER(KIND=JPIM),POINTER:: NSE0L(:)   => NULL()

  REAL(KIND=JPRB),POINTER:: RLAPDI(:)     => NULL()
  REAL(KIND=JPRB),POINTER:: RLAPIN(:)     => NULL()
END TYPE TYPE_LAP

TYPE(TYPE_LAP) :: YRLAP

CONTAINS
! ------------------------------------------------------------------
SUBROUTINE DEALLO_LAP(YDLAP)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TYPE_LAP), INTENT(INOUT) :: YDLAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('YOMLAP:DEALLO_LAP',0,ZHOOK_HANDLE)

CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%NASN0)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%NASM0)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%NASM0G)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%NVALUE)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%MYMS)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%NSPZERO)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%NSE0L)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%RLAPDI)
CALL DEALLOCATE_IF_ASSOCIATED(YDLAP%RLAPIN)

IF (LHOOK) CALL DR_HOOK('YOMLAP:DEALLO_LAP',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_LAP
END MODULE YOMLAP
