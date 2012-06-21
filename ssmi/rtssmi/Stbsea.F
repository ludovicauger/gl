C......................................................................
C
      SUBROUTINE STBSEA (JPCHAN,PRDREF,KNPF,KPROF,KCHAN,KSAT,
     .                  PDCM,PWGHT,PSUMCM,
     .                  PEMSEA,PRDSC)
      
C......................................................................
C
C   Author: L. Phalippou
C   Revised: 18/04/95 Fast model
C......................................................................
C
C  Compute the sea emissivity and scattering of rough sea foam-free
C.......................................................................
C
C  Input:
C
C......................................................................
C
      USE YOMCHAN
      IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sprfvar.h"
#include "obs.h"
#include "Sseapar.h"
#include "Sgeosea.h"
#include "Sgeopth.h"
#include "Sssmifrq.h"
C
C Input:
      INTEGER JPCHAN, KSAT, KNPF
      INTEGER KPROF(JPCHAN),KCHAN(JPCHAN)
      REAL PDCM(JPNSL2,JPCHAN),PWGHT(JPNSL2,JPCHAN),PSUMCM(JPCHAN)
      REAL PRDREF(JPREF,JPCHPF)
C      
C Output:      
      REAL PEMSEA(JPCHAN), PRDSC(JPCHAN)
C      
C Local
      REAL ZEMI(JPNSL2), ZRDSC(JPNSL2)
      REAL ZWGHT(JPNSL2)
C      
      REAL ZRDINT, ZDENOMI
      REAL ZSIGQ
      REAL ZAUX
C
      REAL ZSUM, ZPI, ZPI2
      INTEGER JI,J, JKZ,JKZ1, JF,JS, JZ
      REAL ZFRAC, ZFREQ, ZWIND
C
C......................................................................
C
C     1. INITIALIZATION
100   CONTINUE
      ZPI=ACOS(-1.)
      ZPI2=2.*ZPI
C
C     2. INTEGRATION
200   CONTINUE
      
      DO 280 J=1,NCHAN
        JF=KCHAN(J)
        JS=KPROF(J)
        JZ=NINCI(JS,NUMOBS)                             !Index of incidence
        ZFREQ=FRQMIC(JF,KSAT)
        ZWIND=SURFW(JS)
C
C       Frequency scaling (Wilheit 1979)
        ZFRAC=0.3+0.02*ZFREQ
        IF (ZFRAC.GT.1.) ZFRAC=1.
C        
C       Variance of slopes :
C       Half of the isotropic Cox Munk
        ZSIGQ= (0.0015+ZWIND*2.56E-3)*ZFRAC
        ZDENOMI=1./(ZPI2*ZSIGQ)
C
C       Weight (Cox et Munk * geometry)
        DO 210 JI=1,JPNSL2
          ZAUX=RZVWSQ(JI)/ZSIGQ 
          PDCM(JI,J)=EXP(ZAUX)
          PWGHT(JI,J)=RWF(JI,JZ)*ZDENOMI*PDCM(JI,J)
210     CONTINUE
C
C       Normalize the weight
        ZSUM=0.
        DO 220 JI=1,JPNSL2
          ZSUM=ZSUM+PWGHT(JI,J)
220     CONTINUE
        PSUMCM(J)=ZSUM
        DO 230 JI=1,JPNSL2
          ZWGHT(JI)=PWGHT(JI,J)/PSUMCM(J)
230     CONTINUE
C             
        PRDSC(J)=0.
        PEMSEA(J)=0.
        DO 240 JI=1,JPNSL2
C         Compute the reflection coeff for each slope
          JKZ=MZA(JI,JZ)
          JKZ1=MZA(JI,JZ)+1
C         Interpole the downwelling radiation for each slope                     
          ZRDINT=(PRDREF(JKZ1,J)-PRDREF(JKZ,J))*DZA(JI,JZ)+PRDREF(JKZ,J)
C         The following test for multiple reflection is not needed
C         because it is 'automatic' if ANGZEN is set to a large 
C         positive value (i.e. greater than PI/2) when multiple
C         reflection occurs. In that case (JKZ=JPREF-1, DZA=1.)
C         IF (ANGZEN(JI,JZ).GT.'big value') ZRDINT=PRDREF(JPREF,J)
C              
C         Contributions from each facet
          ZEMI(JI)=PEMSL(JI,J,NUMOBS)*ZWGHT(JI)
          ZRDSC(JI)=(1.-PEMSL(JI,J,NUMOBS))*ZRDINT*ZWGHT(JI)
240     CONTINUE
C
C       Sum up the contributions
        DO 250 JI=1,JPNSL2
          PEMSEA(J)=PEMSEA(J)+ZEMI(JI)
          PRDSC(J)=PRDSC(J)+ZRDSC(JI)
250     CONTINUE
C
280   CONTINUE
C
      RETURN
      END
  
