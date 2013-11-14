      FUNCTION ISRCHFLTPV(N,ARRAY,INC,TARGET,NBITER)

      IMPLICIT NONE
      INTEGER ISRCHFLTPV
      REAL(KIND=8) ::            ARRAY(1+INC*(N-1))
      REAL(KIND=8) :: TARGET
      INTEGER   :: N, INC, NBITER
      INTEGER   :: I
!
      IF (N.LE.0) THEN
        ISRCHFLTPV=0
        RETURN
      ELSE
        IF (NBITER.EQ.3) THEN
        DO 3 I=1,N-NBITER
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
 3      CONTINUE
        DO I=N-NBITER+1,N
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
            ISRCHFLTPV=I
            RETURN
          ENDIF
        ENDDO
        ELSEIF (NBITER.EQ.2) THEN
        DO 2 I=1,N-NBITER
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
             IF ( ARRAY(1+INC*(I)).LT.TARGET ) THEN
                IF ( ARRAY(1+INC*(I+1)).LT.TARGET ) THEN
                      ISRCHFLTPV=I
                      RETURN
                ENDIF
             ENDIF
          ENDIF
 2      CONTINUE
        DO I=N-NBITER+1,N
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
            ISRCHFLTPV=I
            RETURN
          ENDIF
        ENDDO
        ELSEIF (NBITER.EQ.1) THEN
        DO 1 I=1,N-NBITER
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
             IF ( ARRAY(1+INC*(I)).LT.TARGET ) THEN
                      ISRCHFLTPV=I
                      RETURN
             ENDIF
          ENDIF
 1      CONTINUE
        DO I=N-NBITER+1,N
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
            ISRCHFLTPV=I
            RETURN
          ENDIF
        ENDDO
        ELSEIF (NBITER.EQ.0) THEN
        DO 4 I=1,N-NBITER
          IF ( ARRAY(1+INC*(I-1)).LT.TARGET ) THEN
                      ISRCHFLTPV=I
                      RETURN
          ENDIF
 4      CONTINUE
        ELSE
        CALL ABOR1('ISRCHFLTPV: ERROR WITH NBITER VALUE')
        ENDIF
        ISRCHFLTPV=N+1
      ENDIF
      END
