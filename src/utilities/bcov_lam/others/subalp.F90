SUBROUTINE SUBALP(NFLEV,NSMAX,NASM0,NSPEC2,PVOR,FACT1,FACT2,PTB)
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

INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEV
INTEGER(KIND=JPIM), INTENT(IN)  :: NSMAX
INTEGER(KIND=JPIM), INTENT(IN)  :: NASM0(0:NSMAX)
INTEGER(KIND=JPIM), INTENT(IN)  :: NSPEC2
REAL(KIND=JPRB),    INTENT(IN)  :: PVOR(NFLEV,NSPEC2)
REAL(KIND=JPRB),    INTENT(IN)  :: FACT1(NSPEC2)
REAL(KIND=JPRB),    INTENT(IN)  :: FACT2(NSPEC2)
REAL(KIND=JPRB),    INTENT(OUT) :: PTB(NFLEV,NSPEC2)

INTEGER(KIND=JPIM) :: IN, IN1, IN2, INM, INM1, INM2, IRI, JM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------

!            1. Vort->Pb bidiagonal balance

IF (LHOOK) CALL DR_HOOK('SUBALP',0,ZHOOK_HANDLE)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JM,IRI,IN2,IN1,INM1,INM2,INM)
DO JM=0,NSMAX
  DO IRI=0,MIN(1,JM)
   IN2=NSMAX
   IN1=JM
!  first and last lines of bidiag matrix
   INM1=NASM0(JM)+(IN1-JM)*2+IRI
   INM2=NASM0(JM)+(IN2-JM)*2+IRI
   IF (IN1 < IN2) THEN
     PTB(:,INM1)=FACT1(INM1)*PVOR(:,INM1+2)
     PTB(:,INM2)=FACT2(INM2)*PVOR(:,INM2-2)
   ENDIF
!  central lines of bidiagonal matrix
   IF (IN1+1 <= IN2-1) THEN
     DO IN=IN1+1,IN2-1
       INM=NASM0(JM)+(IN-JM)*2+IRI
       PTB(:,INM)=FACT2(INM)*PVOR(:,INM-2)+FACT1(INM)*PVOR(:,INM+2)
     ENDDO
   ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('SUBALP',1,ZHOOK_HANDLE)

END SUBROUTINE SUBALP
