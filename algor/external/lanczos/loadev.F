      SUBROUTINE LOADEV(EV,N,J,NRITZ,RITZ,BND,RITZV,IERR,KPROC,LDOBSC)

!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
C
C     .... Subroutine to load the accepted Ritz values, their associated
C   .... error bounds and Ritz vectors back into memory from FORTRAN I/O
C     .... channel EV.
C
C     .... Input parameters
C
C .... EV    FORTRAN channel containing the accepted Ritz values/vectors
C     .... N     dimension of the eigenproblem
C     .... J     number of Lanczos steps actually taken
C
C     .... Output parameters:
C
C     .... NRITZ number of accepted Ritz values/vectors
C     .... RITZ  accepted Ritz values
C     .... BND   associated (refined) error bounds
C     .... RITZV accepted Ritz vectors, NRITZ of them
C     .... IERR  error condition as reported by READ
C          LDOBSC Lanczos algorithm for observatino error correlations
C     .. Scalar Arguments ..
      INTEGER           EV, IERR, J, N, NRITZ, KPROC
C     .. Array Arguments ..
      REAL BND(J), RITZ(J), RITZV(N,J)
C     .. Local Scalars ..
      INTEGER           I, K
      LOGICAL LDOBSC
      character*2 cev
      character*4 cproc

      REAL(KIND=JPRB) :: ZHOOK_HANDLE

C     .. Executable Statements ..
C

      IF (LHOOK) CALL DR_HOOK('LOADEV',0,ZHOOK_HANDLE)

      write(cev,'(i2.2)') ev
      write(cproc,'(i4.4)') kproc
      NRITZ = 0
      IF (LDOBSC) THEN 
        OPEN (EV,FORM='UNFORMATTED',file='fort.'//cev//cproc)
        write(0,*) 'LOADEV:'
        write(0,*) 'fort.',cev,cproc,' has been opened for reading'
      ENDIF
      REWIND (EV)
      READ (EV) N, J, KAPPA
      DO 20 K = 1, J
         READ (EV,IOSTAT=IERR,ERR=60,END=40) RITZ(K), BND(K),
     *     (RITZV(I,K),I=1,N)
   20 CONTINUE
   40 IERR = 0
      NRITZ = K - 1
   60 CONTINUE
      IF (LDOBSC) close(ev)
      IF (LHOOK) CALL DR_HOOK('LOADEV',1,ZHOOK_HANDLE)
      END
