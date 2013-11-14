      SUBROUTINE PRANGL(J,OUNIT,RNM,TOL,EPS,RATIOQ,RATIOR,COSQR)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!     .. Parameters ..
      INTEGER(KIND=JPIM),PARAMETER :: MAXSTP=301
!     .. Scalar Arguments ..
      REAL(KIND=JPRB) :: EPS
      REAL(KIND=JPRB) :: RATIOQ
      REAL(KIND=JPRB) :: RATIOR
      REAL(KIND=JPRB) :: RNM
      REAL(KIND=JPRB) :: TOL
      INTEGER(KIND=JPIM) :: J
      INTEGER(KIND=JPIM) :: OUNIT
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: COSQR(J)
!     .. Local Scalars ..
      INTEGER(KIND=JPIM) :: I, K
      CHARACTER(LEN=36)     :: DIGIT
      CHARACTER(LEN=MAXSTP) :: LINE
!     .. Data statements ..
      DATA              DIGIT/'0123456789abcdefghijklmnopqrstuvwxyz'/
!     .. Executable Statements ..
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('PRANGL',0,ZHOOK_HANDLE)
      IF (J.LE.0)  THEN
        IF (LHOOK) CALL DR_HOOK('PRANGL',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
      DO 20 I = 1, J
         IF (COSQR(I).EQ.0.0E0) THEN
            LINE(I:I) = '='
         ELSE
            K = NINT(LOG10(ABS(COSQR(I)/EPS))) + 1
            IF (K.LE.0) THEN
               LINE(I:I) = '-'
            ELSE IF (K.GT.36) THEN
               LINE(I:I) = '*'
            ELSE
               LINE(I:I) = DIGIT(K:K)
            END IF
         END IF
   20 CONTINUE
      IF (J.LE.80) THEN
!        WRITE (OUNIT,FMT='(1X,A)') LINE(1:J)
      ELSE IF (J.GT.80 .AND. J.LE.160) THEN
!        WRITE (OUNIT,FMT='(1X,A)') LINE(1:80)
!        WRITE (OUNIT,FMT='(1X,A)') LINE(81:J)
      ELSE IF (J.GT.160 .AND. J.LE.240) THEN
!        WRITE (OUNIT,FMT='(1X,A)') LINE(1:80)
!        WRITE (OUNIT,FMT='(1X,A)') LINE(81:160)
!        WRITE (OUNIT,FMT='(1X,A)') LINE(161:J)
      ELSE
!        WRITE (OUNIT,FMT='(1X,A)') LINE(1:80)
!        WRITE (OUNIT,FMT='(1X,A)') LINE(81:160)
!        WRITE (OUNIT,FMT='(1X,A)') LINE(161:240)
!        WRITE (OUNIT,FMT='(1X,A)') LINE(241:J)
      END IF
      IF (RNM.GE.0.0_JPRB) THEN
         IF (RNM.GT.TOL) THEN
            WRITE (OUNIT,FMT=99999) RATIOQ, RATIOR, RNM
         ELSE
            WRITE (OUNIT,FMT=99999) RATIOQ, RATIOR, RNM, TOL
         END IF
      END IF
      IF (LHOOK) CALL DR_HOOK('PRANGL',1,ZHOOK_HANDLE)
      RETURN
!
99999 FORMAT (1X,1P,'(',D9.2,',',D9.2,')after PRO... new RNM =',D11.3,  &
     &       :' TOL =',D11.3)
      ENDSUBROUTINE PRANGL
