      SUBROUTINE LTRSTAK(KTRACE)
C
C**** *LTRSTAK* - MEMORY MANAGER ROUTINE TO SWITCH SBROUTINE TRACE ON.
C
C     D. W. DENT       E.C.M.W.F.     10/10/84.
C
C     PURPOSE.
C     --------
C
C          *LTRSTAK* SWITCHES ON THE SUBROUTINE TRACEBACK CAPABILITY
C     OF THE MEMORY MANAGER ROUTINES.
C     THIS TRACEBACK RECORDS RECENT SUBROUTINE CALLS TO THE MEMORY MANAGER.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *LTRSTAK(KTRACE)*
C
C               *KTRACE*  - *LOGICAL* = *TRUE* TO SWITCH ON TRACE
C                                     = *FALSE* TO SWITCH OFF TRACE.
C
C     METHOD.
C     -------
C
C          THE TRACEBACK FLAG IN COMMON *IFTABS* IS SET TO *TRUE.*
C
C     EXTERNALS.
C     ----------
C
C          NIL.
C
      IMPLICIT LOGICAL(L)
      LOGICAL KTRACE
#include "mmparam.h"
#include "iftabs.h"
C
C     ------------------------------------------------------------------
C
C*         1.     SWITCH TRACE FLAG ON.
C                 ------ ----- ---- ---
  100 CONTINUE
      LTRSTK=KTRACE
      IDV=NDVOUT
      IF(LTRSTK) THEN
         WRITE(IDV,9901)
 9901    FORMAT('1****************************************************'/
     1          ' * MEMORY MANAGER SUBROUTINE TRACEBACK SWITCHED ON  *'/
     1          ' ****************************************************')
      ELSE
         WRITE(IDV,9902)
 9902    FORMAT('1****************************************************'/
     1          ' * MEMORY MANAGER SUBROUTINE TRACEBACK SWITCHED OFF *'/
     1          ' ****************************************************')
      ENDIF
C
C     ------------------------------------------------------------------
C
      RETURN
      END
