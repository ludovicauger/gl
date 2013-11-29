SUBROUTINE BALFESTAT(NFLEV,NSMAX,NASM0,NSPEC2,PPB,PDIV,PDIVB,PTB,PSPB,SDIV,STPS,SO3,PO3B)

!         statistical balance, vor->P (bidiagonal matrix for each m)
!                      then      P->divb  (vertical matrix for each n)
!                      then P,divu->Tb    (vertical matrix for each n)
!                 optionally     P->O3b   (vertical matrix for each n)
!     Input :
!        pvor,pdiv                     vorticity,divergence
!        fact1(nspec2),fact2(nspec2)   balance coefficients
!        sdiv(nflev,nflev,0:nsmax)     balance matrices
!        stps(nflev+1,2*nflev,0:nsmax) balance matrices
!        so3(nflev,nflev,0:nsmax)      balance matrices (may be non-allocated)
!        ldponly                       if true, just compute balanced P
!        ldozbal                       if true, compute O3b
!     Output :
!        pdivb,ptb,pspb                balanced div,T,lnps
!        po3b                          balanced o3 (defined only if ldozone)
!
!       Author : J. Derber ECMWF Oct 96
!       F. Bouttier, Oct 96 : cleaned
!       F. Bouttier, May 97 : added ozone
!     ----------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEV,NSMAX,NSPEC2
INTEGER(KIND=JPIM), INTENT(IN)  :: NASM0(0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: PPB(NFLEV,NSPEC2)
REAL(KIND=JPRB),    INTENT(IN)  :: PDIV(NFLEV,NSPEC2)
REAL(KIND=JPRB),    INTENT(OUT) :: PDIVB(NFLEV,NSPEC2)
REAL(KIND=JPRB),    INTENT(OUT) :: PTB(NFLEV,NSPEC2)
REAL(KIND=JPRB),    INTENT(OUT) :: PSPB(NSPEC2)
REAL(KIND=JPRB),    INTENT(IN)  :: STPS(NFLEV+1,2*NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN)  :: SDIV(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN),  OPTIONAL :: SO3(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(OUT), OPTIONAL :: PO3B(NFLEV,NSPEC2)

REAL(KIND=JPRB) :: ZDIVU(NFLEV)
INTEGER(KIND=JPIM) :: IN, IN1, IN2, INM, INM1, INM2, IRI, JM, JN
LOGICAL :: LLOZBAL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ----------------------------------------------

IF (LHOOK) CALL DR_HOOK('BALFESTAT',0,ZHOOK_HANDLE)

IF (PRESENT(PO3B) .AND. PRESENT(SO3)) THEN
  LLOZBAL=.TRUE.
ELSEIF(.NOT.PRESENT(PO3B) .AND. .NOT.PRESENT(SO3)) THEN
  LLOZBAL=.FALSE.
ELSE
  CALL ABOR1('BALFESTAT: ERROR IN ARGUMENTS PO3B/SO3')
ENDIF

!           2. Pb,div->divb and Pb,T,divu->Tb,psb vertical balance
!              optionally Pb->o3b vertical balance

DO JM=0,NSMAX
  DO IRI=0,MIN(1,JM)
    DO JN=JM,NSMAX
      INM=NASM0(JM)+(JN-JM)*2+IRI
      PDIVB(:,INM)=MATMUL(SDIV(:,:,JN),PPB(:,INM))
      ZDIVU(:)=PDIV(:,INM)-PDIVB(:,INM)
      PTB(:,INM)=MATMUL(STPS(:,1:NFLEV,JN),PPB(:,INM)) &
                     & +MATMUL(STPS(:,NFLEV+1:2*NFLEV,JN),ZDIVU(:)) 
      PSPB(INM)=SUM(STPS(NFLEV+1,1:NFLEV,JN)*PPB(:,INM)) &
                     & +SUM(STPS(NFLEV+1,NFLEV+1:2*NFLEV,JN)*ZDIVU(:)) 
    ENDDO
  ENDDO
ENDDO

IF (LLOZBAL) THEN
  DO JM=0,NSMAX
    DO IRI=0,MIN(1,JM)
      DO JN=JM,NSMAX
        INM=NASM0(JM)+(JN-JM)*2+IRI
        PO3B(:,INM)=MATMUL(SO3(:,:,JN),PPB(:,INM))
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('BALFESTAT',1,ZHOOK_HANDLE)

END SUBROUTINE BALFESTAT
