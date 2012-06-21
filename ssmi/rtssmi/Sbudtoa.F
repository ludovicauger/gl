C......................................................................
C
      SUBROUTINE SBUDTOA (JPCHAN,PBS,PRDUP,PTAUS,KPROF,KCHAN,KSAT,
     .                   PEMSEA,PRDSC,
     .                   PRDCL,PTBCL) 
C......................................................................
C
C   Author: L. Phalippou
C   Revised: 30/03/95 Fast model
C......................................................................
C
C  BUDTOA: BUDget at Top Of Atmosphere + frequency-->channel sorting
C.......................................................................
C
      USE YOMCHAN
      IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
C
C Input:
      INTEGER JPCHAN,KSAT,KNPF,KPROF(JPCHAN),KCHAN(JPCHAN)
      REAL PBS(JPCHAN),PRDUP(JPCHAN),PTAUS(JPCHAN)
      REAL PEMSEA(JPCHAN),PRDSC(JPCHAN)
C
C Output:
      REAL PRDCL(JPCHAN),PTBCL(JPCHAN) 
C      
C Local:
      INTEGER J
C
C......................................................................
C
C     Budget
      DO J=1,NCHAN
        PRDCL(J)=(PEMSEA(J)*PBS(J)+PRDSC(J))*PTAUS(J)+PRDUP(J)        
      ENDDO
C
C     Radiance to Tb
      CALL SBRIGV(PTBCL,PRDCL,KCHAN,JPCHAN,KSAT)
C
      RETURN
      END
  
