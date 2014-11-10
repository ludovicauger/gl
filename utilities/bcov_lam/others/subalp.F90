SUBROUTINE SUBALP(JM,JN,NFLEV,NSMAX,PVORPLUS2,PVORMINUS2,FACT1,FACT2,PTB)
!
!         statistical balance, vor->P (bidiagonal matrix for each m)
!     Input :
!        pvor                          vorticity
!        fact1(nspec2),fact2(nspec2)   balance coefficients
!     Output :
!        ptb                           balanced P
!
!       Author : J. Derber ECMWF Oct 96
!       F. Bouttier, Oct 96 : cleaned
!       F. Bouttier, May 97 : added ozone
!     ----------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: JM
INTEGER(KIND=JPIM), INTENT(IN)  :: JN
INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEV
INTEGER(KIND=JPIM), INTENT(IN)  :: NSMAX
REAL(KIND=JPRB),    INTENT(IN)  :: PVORPLUS2(NFLEV)
REAL(KIND=JPRB),    INTENT(IN)  :: PVORMINUS2(NFLEV)
REAL(KIND=JPRB),    INTENT(IN)  :: FACT1
REAL(KIND=JPRB),    INTENT(IN)  :: FACT2
REAL(KIND=JPRB),    INTENT(OUT) :: PTB(NFLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------

!            1. Vort->Pb bidiagonal balance

IF (LHOOK) CALL DR_HOOK('SUBALP',0,ZHOOK_HANDLE)

!  default case
PTB(:)=0._JPRB
!  first and last lines of bidiag matrix
IF (JM < NSMAX) THEN
  IF (JN == JM) PTB(:)=FACT1*PVORPLUS2(:)
  IF (JN == NSMAX) PTB(:)=FACT2*PVORMINUS2(:)
ENDIF
!  central lines of bidiagonal matrix
IF (JM+1 <= NSMAX-1) THEN
  IF (JN >= JM+1 .AND. JN <= NSMAX-1) THEN
    PTB(:)=FACT2*PVORMINUS2(:)+FACT1*PVORPLUS2(:)
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SUBALP',1,ZHOOK_HANDLE)

END SUBROUTINE SUBALP
