      SUBROUTINE ANGLES(N,J,RNM,RA,Q,WRK,COSQR)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
C
C
C     .. Parameters ..
      INTEGER           RETRQ
      PARAMETER         (RETRQ=2)
C     .. Scalar Arguments ..
      REAL  RNM
      INTEGER           J, N
C     .. Array Arguments ..
      REAL COSQR(J), Q(N), RA(N), WRK(N)
C     .. Local Scalars ..
      INTEGER           I
C     .. External Functions ..
      REAL  DDOT
      EXTERNAL          DDOT
C     .. External Subroutines ..
      EXTERNAL          STORE
C     .. Executable Statements ..
C
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ANGLES',0,ZHOOK_HANDLE)
      DO 20 I = 1, J - 1
         CALL STORE(N,RETRQ,I,WRK)
         IF (RNM.EQ.0.0E0) THEN
            COSQR(I) = 1.0E0
         ELSE
            COSQR(I) = DDOT(N,RA,1,WRK,1)/RNM
         END IF
   20 CONTINUE
      IF (RNM.EQ.0.0E0) THEN
         COSQR(J) = 1.0E0
      ELSE
         COSQR(J) = DDOT(N,RA,1,Q,1)/RNM
      END IF
      IF (LHOOK) CALL DR_HOOK('ANGLES',1,ZHOOK_HANDLE)
      END
