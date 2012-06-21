      SUBROUTINE ONTR(KTRACE,KTRLIM)
C
C**** *ONTR* - MEMORY MANAGER ROUTINE TO SWITCH TRACE ON.
C
C     J. K. GIBSON     E.C.M.W.F.     17/12/81.
C
C     MODIFIED FOR CRAY X-MP          06/07/83     J. K. GIBSON.
C
C     PURPOSE.
C     --------
C
C          *ONTR* SWITCHES ON THE TRACEBACK CAPABILITY OF THE INTERFACE
C     ROUTINES.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *ONTR(KTRACE,KTRLIM)*
C
C               *KTRACE*  - MAXIMUM NUMBER OF TABLE ENTRIES TO BE
C                           PRINTED WITH TRACE INFORMATION. *KTRACE* = 0
C                           CAUSES THE COMPLETE TABLES TO BE PRINTED.
C               *KTRLIM*  - MAXIMUM NUMBER OF TRACE MESSAGES TO BE
C                           PRINTED BEFORE TRACEBACK IS SWITCHED OFF.
C                           THIS VALUE NEED ONLY BE CODED IF IT IS
C                           DESIRED TO CHANGE THE DEFAULT VALUE OF 100.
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
#include "mmparam.h"
#include "iftabs.h"
C
C     ------------------------------------------------------------------
C
C*         1.     SWITCH TRACE FLAG ON.
C                 ------ ----- ---- ---
  100 CONTINUE
      LTRACE=.TRUE.
      NTRACE=KTRACE+1
      IF (KTRLIM.GT.0) THEN
         NTRLIM=KTRLIM
         NTRNUM=0
      ENDIF
      LBIGTR=KTRACE.EQ.0
      IDV=NDVOUT
      WRITE(IDV,9901)
 9901 FORMAT('1********************************************'/
     1       ' *   MEMORY MANAGER TRACEBACK SWITCHED ON.  *'/
     1       ' ********************************************')
C
C     ------------------------------------------------------------------
C
      RETURN
      END
