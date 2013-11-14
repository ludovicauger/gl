      FUNCTION ISRCHFLE(N,ARRAY,INC,TARGET)
      IMPLICIT NONE
      INTEGER      :: ISRCHFLE
      INTEGER      :: N, INC
      REAL(KIND=8) :: TARGET
      REAL(KIND=8) :: ARRAY(1+INC*(N-1))
      INTEGER      :: I
!
      IF (N.LE.0) THEN
        ISRCHFLE=0
        RETURN
      ELSE
        DO 1 I=1,N
          IF ( ARRAY(1+INC*(I-1)).LE.TARGET ) THEN
            ISRCHFLE=I
            RETURN
          ENDIF
 1      CONTINUE
        ISRCHFLE=N+1
      ENDIF
      END
