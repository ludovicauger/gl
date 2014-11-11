      SUBROUTINE ANGLES(N,J,RNM,RA,Q,WRK,COSQR)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!
!     .. Parameters ..
      INTEGER(KIND=JPIM),PARAMETER :: RETRQ=2
!     .. Scalar Arguments ..
      REAL(KIND=JPRB) :: RNM
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: J
!     .. Array Arguments ..
      REAL(KIND=JPRB) :: COSQR(J)
      REAL(KIND=JPRB) :: Q(N)
      REAL(KIND=JPRB) :: RA(N)
      REAL(KIND=JPRB) :: WRK(N)
!     .. Local Scalars ..
      INTEGER(KIND=JPIM) :: I
!     .. External Functions ..
      REAL(KIND=JPRB),EXTERNAL :: DDOT
!     .. Executable Statements ..
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('ANGLES',0,ZHOOK_HANDLE)
      DO 20 I = 1, J - 1
         CALL STORE(N,RETRQ,I,WRK)
         IF (RNM.EQ.0.0_JPRB) THEN
            COSQR(I) = 1.0_JPRB
         ELSE
            COSQR(I) = DDOT(N,RA,1,WRK,1)/RNM
         END IF
   20 CONTINUE
      IF (RNM.EQ.0.0_JPRB) THEN
         COSQR(J) = 1.0_JPRB
      ELSE
         COSQR(J) = DDOT(N,RA,1,Q,1)/RNM
      END IF
      IF (LHOOK) CALL DR_HOOK('ANGLES',1,ZHOOK_HANDLE)
      ENDSUBROUTINE ANGLES
