      SUBROUTINE LOADEV(EV,N,J,NRITZ,RITZ,BND,RITZV,IERR,KPROC,LDOBSC)

!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!     .... Subroutine to load the accepted Ritz values, their associated
!   .... error bounds and Ritz vectors back into memory from FORTRAN I/O
!     .... channel EV.
!
!     .... Input parameters
!
! .... EV    FORTRAN channel containing the accepted Ritz values/vectors
!     .... N     dimension of the eigenproblem
!     .... J     number of Lanczos steps actually taken
!
!     .... Output parameters:
!
!     .... NRITZ number of accepted Ritz values/vectors
!     .... RITZ  accepted Ritz values
!     .... BND   associated (refined) error bounds
!     .... RITZV accepted Ritz vectors, NRITZ of them
!     .... IERR  error condition as reported by READ
!          LDOBSC Lanczos algorithm for observatino error correlations
!     .. Scalar Arguments ..
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: KAPPA
      INTEGER(KIND=JPIM) :: EV
      INTEGER(KIND=JPIM) :: IERR
      INTEGER(KIND=JPIM) :: J
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: NRITZ
      INTEGER(KIND=JPIM) :: KPROC
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: BND(J)
      REAL(KIND=JPRB) :: RITZ(J)
      REAL(KIND=JPRB) :: RITZV(N,J)
!     .. Local Scalars ..
      INTEGER(KIND=JPIM) :: I, K
      LOGICAL :: LDOBSC
      CHARACTER(LEN=2) :: CEV
      CHARACTER(LEN=4) :: CPROC

      REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     .. Executable Statements ..
!

      IF (LHOOK) CALL DR_HOOK('LOADEV',0,ZHOOK_HANDLE)

      WRITE(CEV,'(i2.2)') EV
      WRITE(CPROC,'(i4.4)') KPROC
      NRITZ = 0
      IF (LDOBSC) THEN
        OPEN (EV,FORM='UNFORMATTED',file='fort.'//cev//cproc)
        WRITE(0,*) 'LOADEV:'
        WRITE(0,*) 'fort.',CEV,CPROC,' has been opened for reading'
      ENDIF
      REWIND (EV)
      READ (EV) N, J, KAPPA
      DO 20 K = 1, J
         READ (EV,IOSTAT=IERR,ERR=60,END=40) RITZ(K), BND(K),           &
     &     (RITZV(I,K),I=1,N)
   20 CONTINUE
   40 IERR = 0
      NRITZ = K - 1
   60 CONTINUE
      IF (LDOBSC) CLOSE(EV)
      IF (LHOOK) CALL DR_HOOK('LOADEV',1,ZHOOK_HANDLE)
      ENDSUBROUTINE LOADEV
