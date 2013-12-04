SUBROUTINE EIGENMD(PMATRIX,PMODES,PEIGENV,KDIM)
!
!      provides an IFS-like interface to DSYEV (LAPACK/BLAS library)
!
!           Input:
!                   PMATRIX  -  Square matrix of dimension KDIM
!                   KDIM     -  Dimension of square matrix PMATRIX
!           Output:
!                   PMODES   -  Matrix of normalized eigenvectors of the
!                               matrix PMATRIX
!                   PEIGENV  -  Sorted square roots of the eigenvalues
!                               in descending order
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE
!
INTEGER(KIND=JPIM), INTENT(IN) :: KDIM
REAL(KIND=JPRB), INTENT(IN)  :: PMATRIX(KDIM,KDIM)
REAL(KIND=JPRB), INTENT(OUT) :: PMODES(KDIM,KDIM),PEIGENV(KDIM)
REAL(KIND=JPRB) :: ZA(KDIM,KDIM),ZWORK(KDIM*KDIM),ZEIGVAL(KDIM)
INTEGER(KIND=JPIM) :: INFO,IWORK
INTEGER(KIND=JPIM) :: J1,J2
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!       1. Solve eigenproblem
!
IF (LHOOK) CALL DR_HOOK('EIGENMD',0,ZHOOK_HANDLE)
ZA(:,:)=PMATRIX(:,:)
IWORK=KDIM*KDIM
CALL DSYEV('V','U',KDIM,ZA,KDIM,ZEIGVAL,ZWORK,IWORK,INFO)
IF (INFO/=0) CALL ABOR1('ABORT IN EIGENMD AFTER CALL TO DSYEV')
!
!       2. Reorder the modes
!          Fix their signs like eigenmd
!
DO J1=1,KDIM
  J2=KDIM-J1+1
  IF(ZEIGVAL(J2) > 0.0_JPRB)THEN
    PEIGENV(J1)=SQRT(ZEIGVAL(J2))
  ELSE
    PEIGENV(J1)=-SQRT(-ZEIGVAL(J2))
  ENDIF
  PMODES(:,J1)=ZA(:,J2)
  IF(PMODES(KDIM,J1)<0.0_JPRB) PMODES(:,J1)=-PMODES(:,J1)
ENDDO
!
IF (LHOOK) CALL DR_HOOK('EIGENMD',1,ZHOOK_HANDLE)
END SUBROUTINE EIGENMD
