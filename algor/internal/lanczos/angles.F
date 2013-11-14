      SUBROUTINE ANGLES(N,J,RNM,RA,Q,WRK,COSQR)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!
!     .. Parameters ..
      INTEGER           RETRQ
      PARAMETER         (RETRQ=2)
!     .. Scalar Arguments ..
      REAL(KIND=8) :: RNM
      INTEGER           J, N
!     .. Array Arguments ..
      REAL(KIND=8) :: COSQR(J), Q(N), RA(N), WRK(N)
!     .. Local Scalars ..
      INTEGER           I
!     .. External Functions ..
      REAL(KIND=8),EXTERNAL :: DDOT
!     .. Executable Statements ..
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ANGLES',0,ZHOOK_HANDLE)
      DO 20 I = 1, J - 1
         CALL STORE(N,RETRQ,I,WRK)
         IF (RNM.EQ.0.0_8) THEN
            COSQR(I) = 1.0_8
         ELSE
            COSQR(I) = DDOT(N,RA,1,WRK,1)/RNM
         END IF
   20 CONTINUE
      IF (RNM.EQ.0.0_8) THEN
         COSQR(J) = 1.0_8
      ELSE
         COSQR(J) = DDOT(N,RA,1,Q,1)/RNM
      END IF
      IF (LHOOK) CALL DR_HOOK('ANGLES',1,ZHOOK_HANDLE)
      ENDSUBROUTINE ANGLES
