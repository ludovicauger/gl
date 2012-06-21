      SUBROUTINE HARRAY(HPNAME,HA,KDIM)
C**   *SUBROUTINE* *HARRAY*  PRINT NAME AND VALUE OF HOLLERITH ARRAY.
C
#include "param.h"
#include "comdoc.h"
C
      INTEGER HA(KDIM)
C
   10 CONTINUE
C
C     ----------------------------------------------------------------
C
C*        1.       PRINT NAME AND VALUE OF ARRAY HA.
C                  ----- ---- --- ----- -- ----- ---
  100 CONTINUE
      WRITE(NOUT,9901) HPNAME,HA
C
C     ----------------------------------------------------------------
C
C*        2.       FORMATS.
C                  --------
  200 CONTINUE
 9901 FORMAT(1H ,A8/,(1H ,2X,12A8))
C
C     ----------------------------------------------------------------
C
      RETURN
      END
