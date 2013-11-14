      FUNCTION I2X(N)
!
      USE PARKIND1, ONLY : JPIM
!
      IMPLICIT NONE
!
      CHARACTER(LEN=6) :: I2X
!     .. Scalar Arguments ..
      INTEGER(KIND=JPIM) :: N
!     .. Local Scalars ..
      INTEGER(KIND=JPIM) :: I, J, K
      CHARACTER(LEN=16) :: XDIGIT
!     .. Data statements ..
      DATA                     XDIGIT/'0123456789abcdef'/
!     .. Executable Statements ..
!
      I2X(1:6) = '     0'
      I = ABS(N)
      DO 20 J = 6, 1, -1
         IF (I.GT.0) THEN
            K = MOD(I,16) + 1
            I2X(J:J) = XDIGIT(K:K)
            I = I/16
         END IF
   20 CONTINUE
      RETURN
      ENDFUNCTION I2X
