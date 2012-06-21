      SUBROUTINE IVAR(HPNAME,KVALUE)
C
C**** *IVAR* - PRINT NAME AND VALUE OF INTEGER VARIABLE.
C
C          J. K. GIBSON     5/2/80.
C
C     *OLYMPUS* *IVAR* MODIFIED FOR *DOCTOR* SYSTEM.
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *IVAR(HPNAME,KVALUE)*
C
C               *HPNAME* - HOLLERITH STRING CONTAINING VARIABLE NAME.
C               *KVALUE* - VALUE OF VARIABLE TO BE PRINTED.
C
      IMPLICIT LOGICAL(L), INTEGER(H), CHARACTER*8(Y)
#include "comdoc.h"
C
C     ------------------------------------------------------------------
C
C*         1.     OUTPUT VARIABLE NAME AND VALUE.
C                 ------ -------- ---- --- ------
C
  100 CONTINUE
      WRITE(NOUT,9901)HPNAME,KVALUE
 9901 FORMAT(1H ,A8,2H =,I12)
C
      RETURN
      END
