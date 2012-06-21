      SUBROUTINE LVAR(HPNAME,LPVAL)
C
C**** *LVAR* - PRINT NAME AND VALUE OF LOGICAL VARIABLE.
C
C          J. K. GIBSON     5/2/80.
C
C     *OLYMPUS* *LVAR* MODIFIED FOR *DOCTOR* SYSTEM.
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *LVAR(HPNAME,KLVAL)*
C
C          *HPNAME* - HOLLERITH STRING CONTAINING VARIABLE NAME.
C          *LPVAL*  - VALUE OF VARIABLE TO BE PRINTED.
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
  110 WRITE(NOUT,9901) HPNAME,LPVAL
 9901 FORMAT(1H ,A8,2H =,11X,L1)
C
      RETURN
      END
