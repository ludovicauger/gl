      INTEGER FUNCTION ISRCHFLTPV(N,ARRAY,INC,TARGET,NBITER)
      REAL             ARRAY(1+INC*(N-1))
C
      IF (N.LE.0) THEN
        ISRCHFLTPV=0
        RETURN
      ELSE
        IF (NBITER.EQ.3) THEN
        DO 3 I=1,N-2
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
             IF ( ARRAY(1+INC*(I)).LT.TARGET ) THEN
                IF ( ARRAY(1+INC*(I+1)).LT.TARGET ) THEN
                   IF ( ARRAY(1+INC*(I+2)).LT.TARGET ) THEN
                      ISRCHFLTPV=I
                      RETURN
                   ENDIF
                ENDIF
             ENDIF
          ENDIF
3       CONTINUE
        ELSEIF (NBITER.EQ.2) THEN
        DO 2 I=1,N-1
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
             IF ( ARRAY(1+INC*(I)).LT.TARGET ) THEN
                IF ( ARRAY(1+INC*(I+1)).LT.TARGET ) THEN
                      ISRCHFLTPV=I
                      RETURN
                ENDIF
             ENDIF
          ENDIF
2       CONTINUE
        ELSEIF (NBITER.EQ.1) THEN
        DO 1 I=1,N
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
             IF ( ARRAY(1+INC*(I)).LT.TARGET ) THEN
                      ISRCHFLTPV=I
                      RETURN
             ENDIF
          ENDIF
1       CONTINUE 
        ELSEIF (NBITER.EQ.0) THEN
        DO 4 I=1,N
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
                      ISRCHFLTPV=I
                      RETURN
          ENDIF
4       CONTINUE
        ELSE 
        CALL ABORT()
        ENDIF
        ISRCHFLTPV=N+1
      ENDIF
      END
