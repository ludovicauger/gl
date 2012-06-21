      INTEGER FUNCTION ISRCHILE(N,IARRAY,INC,ITARGET)
      INTEGER IARRAY(1+INC*(N-1))
      INTEGER INC, ITARGET
C
      IF (N.LE.0) THEN
        ISRCHILE=0
        RETURN
      ELSE
        DO 1 I=1,N
          IF ( IARRAY(1+INC*(I-1)).LE.ITARGET ) THEN
            ISRCHILE=I
            RETURN
          ENDIF
1       CONTINUE
        ISRCHILE=N+1
      ENDIF
      END
