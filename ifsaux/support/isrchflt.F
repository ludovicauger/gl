      INTEGER FUNCTION ISRCHFLT(N,ARRAY,INC,TARGET)
      REAL             ARRAY(1+INC*(N-1))
C
      IF (N.LE.0) THEN
        ISRCHFLT=0
        RETURN
      ELSE
        DO 1 I=1,N
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
            ISRCHFLT=I
            RETURN
          ENDIF
1       CONTINUE
        ISRCHFLT=N+1
      ENDIF
      END
