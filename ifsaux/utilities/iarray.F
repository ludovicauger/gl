      SUBROUTINE IARRAY(HPNAME,KA,KDIM)
C
C**   *SUBROUTINE* *IARRAY*  PRINT NAME AND VALUE OF INTEGER ARRAY.
C
#include "param.h"
#include "comdoc.h"
C
      DIMENSION KA(KDIM)
C
   10 CONTINUE
C
C     ----------------------------------------------------------------
C
C*        1.       PRINT NAME AND VALUE OF ARRAY KA.
C                  ----- ---- --- ----- -- ----- ---
  100 CONTINUE
      WRITE(NOUT,9901) HPNAME,KA
C
C     ----------------------------------------------------------------
C
C*        2.       FORMATS.
C                  --------
  200 CONTINUE
 9901 FORMAT(1H ,A8/,(1H ,2X,8I12))
C
C     ----------------------------------------------------------------
C
      RETURN
      END
