C......................................................................
C
      SUBROUTINE SBUDTOAK  (JPCHAN,PBS,PRDUP,PTAUS,KPROF,KCHAN,KSAT,
     .                     PEMSEA,PRDSC,
     .                     PRDCL,PTBCL, 
     .                     PBS5,PRDUP5,PTAUS5,
     .                     PEMSEA5,PRDSC5,
     .                     PRDCL5,PTBCL5) 
C......................................................................
C
C   K of BUDTOA
C
C   Author: L. Phalippou
C   Revised: 31/05/95 Fast model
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
#include "Sssmifrq.h"
C
C Input:
      INTEGER JPCHAN,KSAT,KNPF,KPROF(JPCHAN),KCHAN(JPCHAN)
      REAL PBS(JPCHAN),PRDUP(JPCHAN),PTAUS(JPCHAN)
      REAL PBS5(JPCHAN),PRDUP5(JPCHAN),PTAUS5(JPCHAN)
      REAL PEMSEA(JPCHAN),PRDSC(JPCHAN)
      REAL PEMSEA5(JPCHAN),PRDSC5(JPCHAN)
      REAL PRDCL5(JPCHAN),PTBCL5(JPCHAN) 
C
C Output:
      REAL PRDCL(JPCHAN),PTBCL(JPCHAN) 
C      
C Local:
      REAL ZA
      INTEGER J
C
C......................................................................
C
C     Radiance to Tb
      CALL SBRIGVK(PTBCL,PRDCL,PTBCL5,PRDCL5,KCHAN,JPCHAN,KSAT)
C      
C     Budget
      DO J=1,NCHAN
        ZA=PRDCL(J)*PTAUS5(J)
        PBS(J)=PBS(J)+PEMSEA5(J)*ZA
        PEMSEA(J)=PEMSEA(J)+PBS5(J)*ZA
        PRDSC(J)=PRDSC(J)+ZA
        PTAUS(J)=PTAUS(J)+(PEMSEA5(J)*PBS5(J)+PRDSC5(J))*PRDCL(J)
        PRDUP(J)= PRDUP(J)+PRDCL(J)
        PRDCL(J)=0.
      ENDDO
C
C
      RETURN
      END
  
