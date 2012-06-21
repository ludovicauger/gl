C......................................................................
C
      SUBROUTINE STBSEAK  (JPCHAN,PRDREF,KNPF,KPROF,KCHAN,KSAT,
     .                    PEMSEA,PRDSC,
     .                    PRDREF5,
     .                    PDCM5,PWGHT5,PSUMCM5,
     .                    PEMSEA5,PRDSC5)
C......................................................................
C   K OF TBSEA
C   Author: L. Phalippou
C   Revised: 31/05/95 Fast model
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
#include "Sprfvark.h"
#include "obs.h"
#include "Sseapar.h"
#include "Sgeosea.h"
#include "Sgeopth.h"
#include "Sssmifrq.h"
C
C Input:
      INTEGER JPCHAN, KSAT, KNPF
      INTEGER KPROF(JPCHAN),KCHAN(JPCHAN)
      REAL PDCM5(JPNSL2,JPCHAN),PWGHT5(JPNSL2,JPCHAN),PSUMCM5(JPCHAN)
      REAL PRDREF(JPREF,JPCHPF), PRDREF5(JPREF,JPCHPF)
      REAL PEMSEA5(JPCHAN),PRDSC5(JPCHAN)
C      
C Output:      
      REAL PEMSEA(JPCHAN),PRDSC(JPCHAN)
C      
C Local
      REAL ZDCM, ZSUMCM, ZSUMCM2
      REAL ZEMI(JPNSL2),ZRDSC(JPNSL2)
      REAL ZWGHT(JPNSL2),ZWGHT5(JPNSL2)
      REAL ZLOC(JPNSL2)
C      
      REAL ZRDINT, ZRDINT5, ZDENOMI, ZDENOMI5
      REAL ZSIGQ, ZSIGQ5, ZSIGQ52
      REAL ZAUX
      REAL ZLOC1,ZLOC2
C
      REAL ZSUM, ZPI, ZPI2
      INTEGER JI,J, JKZ,JKZ1, JF,JS, JZ
      INTEGER JIM1
      REAL ZFRAC, ZFREQ, ZWIND, ZWIND5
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
c      
      DO 280 J=1,NCHAN
C       JF=KCHAN(J)
        JF=J
C       JS=KPROF(J)
        JS=1
        JZ=NINCI(JS,NUMOBS)
        ZFREQ=FRQMIC(JF,KSAT)
        ZWIND5=SURFW5(JS)
        ZSIGQ=0.
        ZWIND=0.
C
C       Frequency scaling (Wilheit 1979)
        ZFRAC=0.3+0.02*ZFREQ
        IF (ZFRAC.GT.1.) ZFRAC=1.
C        
C       Variance of slopes :
C       Half of the isotropic Cox Munk
        ZSIGQ5= (0.0015+ZWIND5*2.56E-3)*ZFRAC
        ZSIGQ52=ZSIGQ5*ZSIGQ5
        ZDENOMI5=1./(ZPI2*ZSIGQ5)
C
        DO 10 JI=1,JPNSL2
          ZWGHT5(JI)=PWGHT5(JI,J)/PSUMCM5(J)
10      CONTINUE
C
        ZSUM=0.
C        
C       Sum up the contributions
        DO 250 JI=1,JPNSL2
          ZRDSC(JI)=PRDSC(J)
          ZEMI(JI)=PEMSEA(J)
250     CONTINUE
        PRDSC(J)=0.
        PEMSEA(J)=0.
C
        DO 251 JI=1,JPNSL2
          ZWGHT(JI)=0.
251     CONTINUE
C        
        DO 240 JI=1,JPNSL2
          ZRDINT=0.
C         Compute the reflection coeff for each slope
          JKZ=MZA(JI,JZ)
          JKZ1=MZA(JI,JZ)+1
C         Interpole the downwelling radiation for each slope                     
          ZRDINT5=
     .      (PRDREF5(JKZ1,J)-PRDREF5(JKZ,J))*DZA(JI,JZ)+PRDREF5(JKZ,J)
C          
C         Contributions from each facet
          ZAUX=(1.-PEMSL(JI,J,NUMOBS))*ZRDSC(JI)
          ZWGHT(JI)=ZWGHT(JI)+ZAUX*ZRDINT5
          ZRDINT=ZRDINT+ZAUX*ZWGHT5(JI)
          ZRDSC(JI)=0.
          ZWGHT(JI)=ZWGHT(JI)+PEMSL(JI,J,NUMOBS)*ZEMI(JI)
          ZEMI(JI)=0.
          ZLOC(JI)=ZRDINT
240     CONTINUE
C
        DO 241 JI=1,JPNSL2
          JKZ=MZA(JI,JZ)
          JKZ1=MZA(JI,JZ)+1
          PRDREF(JKZ1,J)=PRDREF(JKZ1,J)+ZLOC(JI)*DZA(JI,JZ)
          PRDREF(JKZ,J)=PRDREF(JKZ,J)+ZLOC(JI)*(1.-DZA(JI,JZ))
 241     CONTINUE
C
C
C TRY TO VECTORIZE LOOP 241
C       JKZ=MZA(1,JZ)
C       PRDREF(JKZ,J)=PRDREF(JKZ,J)+ZLOC(1)*(1.-DZA(1,JZ))
C       DO 241 JI=2,JPNSL2
C         JKZ=MZA(JI,JZ)
C         JIM1=JI-1
C         PRDREF(JKZ,J)=PRDREF(JKZ,J)+ZLOC(JIM1)*DZA(JIM1,JZ)
C         PRDREF(JKZ,J)=PRDREF(JKZ,J)+ZLOC(JI)*(1.-DZA(JI,JZ))
C241     CONTINUE
C        JKZ=MZA(JPNSL2,JZ)+1
C        PRDREF(JKZ,J)=PRDREF(JKZ,J)+ZLOC(JPNSL2)*DZA(JPNSL2,JZ)
C END TRY - UNSUCCESSFUL 

         
C
        ZSUMCM2=PSUMCM5(J)*PSUMCM5(J)
        ZSUMCM=0.
        DO 230 JI=1,JPNSL2
          ZSUMCM=ZSUMCM-ZWGHT(JI)*PWGHT5(JI,J)/ZSUMCM2
          ZWGHT(JI)=ZWGHT(JI)*PSUMCM5(J)/ZSUMCM2
230     CONTINUE
C
        ZSUM=ZSUM+ZSUMCM
        ZSUMCM=0.
C        
C       Normalize the weight
        DO 220 JI=1,JPNSL2
          ZWGHT(JI)=ZWGHT(JI)+ZSUM
220     CONTINUE

C       Weight (Cox et Munk * geometry)
        ZDENOMI=0.
        DO 210 JI=1,JPNSL2
          ZAUX=0.
          ZDCM=0.
          ZDCM=ZDCM+RWF(JI,JZ)*ZDENOMI5*ZWGHT(JI)
          ZDENOMI=ZDENOMI+RWF(JI,JZ)*ZWGHT(JI)*PDCM5(JI,J)
          ZWGHT(JI)=0.
          ZAUX=ZAUX+PDCM5(JI,J)*ZDCM
          ZSIGQ=ZSIGQ-RZVWSQ(JI)*ZAUX/(ZSIGQ52)
210     CONTINUE
C
        ZSIGQ=ZSIGQ-ZDENOMI/(ZPI2*ZSIGQ52)
        ZDENOMI=0.
C        
        ZWIND=ZWIND+(ZSIGQ*2.56E-3)*ZFRAC
        ZSIGQ=0.
C
        SURFW(J)=SURFW(J)+ZWIND
        ZWIND=0.
C
280   CONTINUE
C
      RETURN
      END
  
