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
#include "precision.h"
C
      LOGICAL LPCRAY
C
#if  defined ( DEC ) || defined ( RS6K ) || defined ( HPPA ) || defined ( SUN )
      PARAMETER ( LPCRAY=.FALSE. )
#else
C     SX4, VPP and CRAY IS DEFAULT
      PARAMETER ( LPCRAY=.TRUE. )
#endif
C
      INTEGER KLEN
C
      REAL (KIND=JPDBLR) PMAX, PMIN
C
      REAL (KIND=JPDBLR) PARRAY (KLEN)
C
      INTEGER IMIN, IMAX
C
      INTEGER ISMAX, ISMIN
      EXTERNAL ISMAX, ISMIN
C
      INTEGER J
C
      IF (LPCRAY) THEN
C**
C       1.  -  CODE FOR CRAY COMPUTERS.
C
        IMAX=ISMAX (KLEN,PARRAY,1)
        IMIN=ISMIN (KLEN,PARRAY,1)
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
        PMAX = MAX (PMAX,PARRAY(J))
        PMIN = MIN (PMIN,PARRAY(J))
  201   CONTINUE
C
      ENDIF
C
      RETURN
C
      END
