      SUBROUTINE MXMN_MF (PARRAY,KLEN,PMAX,PMIN)
C
C*******************************************************************
C*
C*    NAME      : MXMN
C*
C*    FUNCTION  : RETURN MAXIMUM AND MINIMUM VALUES FROM AN ARRAY
C*                OF FLOATING POINT NUMBERS.
C*
C*    INPUT     : PARRAY - ARRAY OF NUMBERS
C*                KLEN   - LAST WORD OF THIS ARRAY
C*
C*    OUTPUT    : PMAX - MAXIMUM VALUE
C*                PMIN - MINIMUM VALUE
C*
C*
C*     JOHN HENNESSY, ECMWF, 22 APRIL 1985
C*
C*    Modified by Jean CLOCHARD, French DMN, January 1990.
C*
C*******************************************************************
C
      LOGICAL LPCRAY
C
      PARAMETER ( LPCRAY=.TRUE. )
C
      REAL PARRAY(KLEN)
C
      IF (LPCRAY) THEN
C**
C       1.  -  CODE FOR CRAY COMPUTERS.
C
        IMAX=ISMAX (KLEN,PARRAY(1),1)
        IMIN=ISMIN (KLEN,PARRAY(1),1)
        PMAX=PARRAY(IMAX)
        PMIN=PARRAY(IMIN)
      ELSE
C**
C       2.  -  CODE FOR OTHER COMPUTERS.
C
        PMAX = PARRAY(1)
        PMIN = PARRAY(1)
C
        DO 201 J=2,KLEN
        PMAX = AMAX1 (PMAX,PARRAY(J))
        PMIN = AMIN1 (PMIN,PARRAY(J))
  201   CONTINUE
C
      ENDIF
C
      RETURN
C
      END
