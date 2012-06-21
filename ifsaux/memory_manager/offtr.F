      SUBROUTINE OFFTR
C
C**** *OFFTR* - MEMORY MANAGER ROUTINE TO SWITCH TRACE OFF.
C
C     J. K. GIBSON     E.C.M.W.F.     17/12/81.
C
C     MODIFIED FOR X-MP               06/07/83     J. K. GIBSON.
C
C     PURPOSE.
C     --------
C
C          *OFFTR* SWITCHES OFF THE TRACEBACK CAPABILITY OF THE
C     MEMORY MANAGER ROUTINES.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *OFFTR*
C
C               *OFFTR* HAS NO PARAMETERS.
C
C     METHOD.
C     -------
C
C          THE TRACEBACK FLAG IN COMMON *IFTABS* IS SET TO *FALSE.*
C
C     EXTERNALS.
C     ----------
C
C          NIL.
C
      IMPLICIT LOGICAL(L)
#include "mmparam.h"
#include "iftabs.h"
C
C     ------------------------------------------------------------------
C
C*         1.     SWITCH TRACE FLAG OFF.
C                 ------ ----- ---- ---
  100 CONTINUE
      LTRACE=.FALSE.
      NTRACE=0
      LBIGTR=.TRUE.
      IDV=NDVOUT
      WRITE(IDV,9901)
 9901 FORMAT('-********************************************'/
     1       ' *   MEMORY MANAGER TRACEBACK SWITCHED OFF. *'/
     1       ' ********************************************'/
     1       '1')
C
C     ------------------------------------------------------------------
C
      RETURN
      END
