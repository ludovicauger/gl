      SUBROUTINE LARRAY(HPNAME,LPA,KDIM)
C
C**** *LARRAY* - PRINT NAME AND VALUE OF LOGICAL ARRAY
C
C        M.HAMRUD 30/01/85.
C
C     *OLYMPUS* *LARRAY* MODIFIED FOR *DOCTOR* SYSTEM
C
C**   INTERFACE.
C        ---------
C
C        *CALL* *LARRAY(HPNAME,LPA,KDIM)
C           *HPNAME* - NAME OF ARRAY
C           *LPA* - ARRAY TO BE PRINTED
C           *KDIM* - DIMENSION OF *HPNAME*
C
#include "comdoc.h"
C
      LOGICAL LPA
      DIMENSION LPA(KDIM)
C
C     ------------------------------------------------------------------
C
C*       1.    PRINT NAME AND VALUE OF ARRAY LPA.
C              ----------------------------------
C
  100 CONTINUE
C
      WRITE(NOUT,9901) HPNAME,(LPA(J),J=1,KDIM)
C
 9901 FORMAT(1H,A8/(1H,2X,8L12))
C
      RETURN
      END
