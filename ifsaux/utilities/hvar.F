      SUBROUTINE HVAR(HPNAME,HVALUE)
C
C**** *HVAR* - PRINT NAME AND VALUE OF *CHARACTER* VARIABLE.
C
C          J. K. GIBSON     5/2/80.
C
C     *OLYMPUS* *HVAR* MODIFIED FOR *DOCTOR* SYSTEM.
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *HVAR(HPNAME,KVALUE)*
C
C               *HPNAME* - HOLLERITH STRING CONTAINING VARIABLE NAME.
C               *HVALUE* - VALUE OF VARIABLE TO BE PRINTED.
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
      WRITE(NOUT,9901) HPNAME,HVALUE
 9901 FORMAT(1H ,A8,2H =,2X,A10)
C
      RETURN
      END
