      SUBROUTINE RVAR(HPNAME,PVALUE)
C
C**** *RVAR* - PRINT NAME AND VALUE OF REAL VARIABLE.
C
C          J. K. GIBSON     5/2/80.
C
C     *OLYMPUS* *RVAR* MODIFIED FOR *DOCTOR* SYSTEM.
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *RVAR(HPNAME,PVALUE)*
C
C          *HPNAME* - HOLLERITH STRING CONTAINING VARIABLE NAME.
C          *PVALUE* - VALUE OF VARIABLE TO BE PRINTED.
C
      IMPLICIT LOGICAL(L), INTEGER(H), CHARACTER*8(Y)
#include "comdoc.h"
C
C     ------------------------------------------------------------------
C
C*         1.     OUTPUT VARIABLE NAME AND ITS VALUE.
C                 ------ -------- ---- --- --- ------
C
  100 CONTINUE
      WRITE(NOUT,9901)HPNAME,PVALUE
 9901 FORMAT(1H ,A8,3H = ,F20.7)
C
      RETURN
      END
