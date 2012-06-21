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
C*    R. El Khatib 2004-10-12 MAXVAL,MINVAL
C*
C*******************************************************************
C
#include "precision.h"
C
      INTEGER KLEN
      REAL (KIND=JPDBLR) PMAX, PMIN
      REAL (KIND=JPDBLR) PARRAY (KLEN)
C
      PMAX = MAXVAL(PARRAY)
      PMIN = MINVAL(PARRAY)

      RETURN
C
      END
