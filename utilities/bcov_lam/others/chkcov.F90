SUBROUTINE CHKCOV(PCOV,KDIM,NSMAX,CDTAG)
!
!       Check the good behaviour of a set of covariances
!
!                          F. Bouttier ECMWF Oct 96
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE
!
INTEGER(KIND=JPIM), PARAMETER :: JPLUN=67
INTEGER(KIND=JPIM) :: KDIM,NSMAX
REAL(KIND=JPRB) :: PCOV(KDIM,KDIM,0:NSMAX)
REAL(KIND=JPRB) :: ZMAT(KDIM,KDIM),ZVEC(KDIM,KDIM),ZVAL(KDIM)
CHARACTER(LEN=*) :: CDTAG
CHARACTER(LEN=20) :: CFILE
INTEGER(KIND=JPIM) :: J1,J2,JN
REAL(KIND=JPRB) :: ZAVG,ZMAX,ZZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!         1. Check symmetry
!
IF (LHOOK) CALL DR_HOOK('CHKCOV',0,ZHOOK_HANDLE)
PRINT*,'    checking symmetry'
DO JN=0,NSMAX
  ZMAX=0.0_JPRB
  ZAVG=0.0_JPRB
  DO J1=1,KDIM
    ZAVG=ZAVG+PCOV(J1,J1,JN)/REAL(KDIM,KIND=JPRB)
    DO J2=1,J1-1
      ZMAX=MAX(ZMAX, ABS(PCOV(J1,J2,JN)-PCOV(J2,J1,JN)) )
    ENDDO
  ENDDO
  if (zmax>zavg*1.E-4_JPRB) PRINT*,' Warning :',                       &
     & ' NONSYMMETRIC AT N=',JN,' MAXDIFF=',ZMAX 
ENDDO
!
!         2. Check positive definiteness & condition number
!
PRINT*,'   checking positive definiteness'
CFILE='conum'//cdtag//'.y'
PRINT*,'   & writing condition numbers on file ',cfile
OPEN(JPLUN,FILE=CFILE)
DO JN=0,NSMAX
  ZMAT(:,:)=PCOV(:,:,JN)
  CALL CHKCOV_EIGENMD(ZMAT,ZVEC,ZVAL,KDIM)
  IF (ZVAL(KDIM)<TINY(ZZZ)) THEN
    IF(ABS(ZVAL(KDIM))<ZVAL(1)*1.E-4_JPRB)THEN
      PRINT*,' Warning: weakly nondefpos n=',jn,                  &
              & ' MINEIGVAL=',ZVAL(KDIM) 
      WRITE(JPLUN,*) JN,999.0_JPRB
    ELSEIF(ABS(ZVAL(KDIM)*ZVAL(1))<TINY(ZZZ))THEN
      PRINT*,' ERROR - null covariances at n=',jn
      WRITE(JPLUN,*) JN,0.0_JPRB
    ELSE
      PRINT*,' ERROR - strongly negative at n=',jn,               &
              & ' MINAXEIGVALS=',ZVAL(KDIM),ZVAL(1) 
      WRITE(JPLUN,*) JN,999.0_JPRB
    ENDIF
  ELSE
    WRITE(JPLUN,*) JN,ZVAL(1)/ZVAL(KDIM)
  ENDIF
ENDDO
CLOSE(JPLUN)
!
IF (LHOOK) CALL DR_HOOK('CHKCOV',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE CHKCOV_EIGENMD(PMATRIX,PMODES,PEIGENV,KDIM)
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
IF (LHOOK) CALL DR_HOOK('CHKCOV_EIGENMD',0,ZHOOK_HANDLE)
ZA(:,:)=PMATRIX(:,:)
IWORK=KDIM*KDIM
CALL DSYEV('V','U',KDIM,ZA,KDIM,ZEIGVAL,ZWORK,IWORK,INFO)
IF (INFO/=0) CALL ABOR1('ABORT IN CHKCOV_EIGENMD AFTER CALL TO DSYEV')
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
IF (LHOOK) CALL DR_HOOK('CHKCOV_EIGENMD',1,ZHOOK_HANDLE)
END SUBROUTINE CHKCOV_EIGENMD

END SUBROUTINE CHKCOV
