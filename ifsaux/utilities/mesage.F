      SUBROUTINE MESAGE(HAMES)
C
C**   *SUBROUTINE* *MESAGE* PRINT 48 CHARACTERS MESSAGE ON CHANNEL NOUT.
C
      INTEGER HAMES(6)
C
#include "param.h"
#include "comdoc.h"
C
   10 CONTINUE
C
C     ----------------------------------------------------------------
C
C*        1.       WRITE MESSAGE.
C                  ----- --------
  100 CONTINUE
      WRITE(NOUT,901) HAMES
C
C     ----------------------------------------------------------------
C
C*        9.       FORMAT.
C                  -------
  900 CONTINUE
  901 FORMAT(1H ,6A8)
C
C     ----------------------------------------------------------------
C
      RETURN
      END
