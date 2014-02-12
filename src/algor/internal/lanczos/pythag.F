      FUNCTION PYTHAG(A,B)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!     FINDS SQRT(A**2+B**2) WITHOUT OVERFLOW OR DESTRUCTIVE UNDERFLOW
!
      IMPLICIT NONE
!
      REAL(KIND=JPRB) :: PYTHAG
!     .. Scalar Arguments ..
      REAL(KIND=JPRB) :: A
      REAL(KIND=JPRB) :: B
!     .. Local Scalars ..
      REAL(KIND=JPRB) :: P, R, S, T, U
!     .. Executable Statements ..
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('PYTHAG',0,ZHOOK_HANDLE)
      P = MAX(ABS(A),ABS(B))
      IF (P.EQ.0.0E0) GO TO 40
      R = (MIN(ABS(A),ABS(B))/P)**2
   20 CONTINUE
      T = 4.0_JPRB + R
      IF (T.EQ.4.0_JPRB) GO TO 40
      S = R/T
      U = 1.0_JPRB + 2.0_JPRB*S
      P = U*P
      R = (S/U)**2*R
      GO TO 20
   40 PYTHAG = P
      IF (LHOOK) CALL DR_HOOK('PYTHAG',1,ZHOOK_HANDLE)
      ENDFUNCTION PYTHAG
