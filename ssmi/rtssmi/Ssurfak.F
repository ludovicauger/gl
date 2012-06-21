C......................................................................
C
      SUBROUTINE SSURFAK  (JPCHAN,PBS,PRDDN,PTAUS,KNPF,KPROF,KCHAN,KSAT,
     .                    PFMCV,PEMSRG,PEMSFM,PEMSEA,
     .                    PRDSCR,PRDSCF,PRDSC,
     .                    PBS5,PRDDN5,PTAUS5,
     .                    PDCM5,PWGHT5,PSUMCM5,PTAUSZ5,
     .                    PFMCV5,PEMSRG5,PEMSFM5,PEMSEA5,
     .                    PRDSCR5,PRDSCF5,PRDSC5)
C......................................................................
C
C   Author: L. Phalippou
C   Revised: 30/03/95 Fast model
C......................................................................
C
C  TL OF SURFA
C  Compute the sea surface contribution (rough+foam)
C.......................................................................
C
      USE YOMCHAN
      IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sprfvark.h"
#include "Sgeopth.h"
#include "Sgeosea.h"
#include "Sssmifrq.h"
C
C Input:
      INTEGER JPCHAN,KSAT,KNPF,KPROF(JPCHAN),KCHAN(JPCHAN)
      REAL PBS(JPCHAN),PRDDN(JPCHAN),PTAUS(JPCHAN)
      REAL PBS5(JPCHAN),PRDDN5(JPCHAN),PTAUS5(JPCHAN)
      REAL PEMSRG5(JPCHAN),PRDSCR5(JPCHAN)
      REAL PEMSFM5(JPCHAN),PRDSCF5(JPCHAN)
      REAL PEMSEA5(JPCHAN),PRDSC5(JPCHAN)
      REAL PFMCV5(JPCHAN)
      REAL PDCM5(JPNSL2,JPCHAN), PWGHT5(JPNSL2,JPCHAN)
      REAL PSUMCM5(JPCHAN),PTAUSZ5(JPREF,JPCHAN)
C      
C Output:      
      REAL PEMSRG(JPCHAN),PRDSCR(JPCHAN)
      REAL PEMSFM(JPCHAN),PRDSCF(JPCHAN)
      REAL PEMSEA(JPCHAN),PRDSC(JPCHAN)
      REAL PFMCV(JPCHAN)
C      
C Local:
      REAL ZWIND,ZWIND5,ZFMCV1,ZFMCV15
      REAL ZX1,ZX2,ZX3,ZX4,ZX6,ZXDEN,ZTHETA
      REAL ZPATH
      REAL ZRDREF(JPREF,JPCHPF),ZRDREF5(JPREF,JPCHPF)
      REAL ZTAUMIN, ZTAUMAX
      INTEGER J,JS,JR
      DATA ZTAUMIN/0.0001/   ! Min transmittance 
      DATA ZTAUMAX/0.9999/   ! Max transmittance 
C
C......................................................................
C
C     Initialization
C
 10   CONTINUE
      DO 12 J=1,NCHAN
        JS=KPROF(J)
        ZPATH=XPATH(JS)
        IF ((PTAUS5(J).GE.ZTAUMIN).AND.(PTAUS5(J).LE.ZTAUMAX)) THEN
          ZX1=1.-PTAUS5(J)
          DO 11 JR=1,JPREF-1
            ZRDREF5(JR,J)=PRDDN5(J)*(1.-PTAUSZ5(JR,J))/ZX1
            ZRDREF(JR,J)=0.
 11       CONTINUE
        ELSE
          DO 14 JR=1,JPREF-1
            ZRDREF5(JR,J)=PRDDN5(J)
            ZRDREF(JR,J)=0.
 14       CONTINUE
        ENDIF
C       Last sample is singular (PI/2)
        ZRDREF5(JPREF,J)=PBS5(J)
        ZRDREF(JPREF,J)=0.
 12   CONTINUE
C 
C     4.Budget rough sea + foam      
C     -------------------------
 400  CONTINUE
      DO J=1,NCHAN
        ZFMCV1=0.
        ZWIND=0.
        JS=KPROF(J)
        ZWIND5=SURFW5(JS)
        ZFMCV15=1.-PFMCV5(J)
C       Foam cover from Monahan,
C       J.Physical Oceano.,dec1980,Vol10,pp 2094-2099
        ZFMCV1=ZFMCV1+PRDSCR5(J)*PRDSC(J)
        PRDSCR(J)=PRDSCR(J)+ZFMCV15*PRDSC(J)
        PFMCV(J)=PFMCV(J)+PRDSCF5(J)*PRDSC(J)
        PRDSCF(J)=PRDSCF(J)+PFMCV5(J)*PRDSC(J)
        PRDSC(J)=0.
C
        PFMCV(J)=PFMCV(J)+(1.-PEMSFM5(J))*PRDDN5(J)*PRDSCF(J)
        PRDDN(J)=PRDDN(J)+(1.-PEMSFM5(J))*PFMCV5(J)*PRDSCF(J)
        PEMSFM(J)=PEMSFM(J)-PRDDN5(J)*PFMCV5(J)*PRDSCF(J)
        PRDSCF(J)=0.
C
        ZFMCV1=ZFMCV1+PEMSRG5(J)*PEMSEA(J)
        PEMSRG(J)=PEMSRG(J)+ZFMCV15*PEMSEA(J)
        PFMCV(J)=PFMCV(J)+PEMSFM5(J)*PEMSEA(J)
        PEMSFM(J)=PEMSFM(J)+PFMCV5(J)*PEMSEA(J)
        PEMSEA(J)=0.
C                    
        PFMCV(J)=PFMCV(J)-ZFMCV1
C       Foam cover from Monahan,
C       J.Physical Oceano.,dec1980,Vol10,pp 2094-2099
        ZWIND=ZWIND+(2.95E-6*3.52*ZWIND5**2.52)*PFMCV(J)
        PFMCV(J)=0.
        SURFW(J)=SURFW(J)+ZWIND
      ENDDO    
C          
C     3. Sea Foam Emissivities
C     ------------------------
 300  CONTINUE
       DO J=1,NCHAN
         PEMSFM(J)=0.
       ENDDO
C
C     2. RT at the sea surface (Rough sea)
C     ------------------------
C     
 200  CONTINUE
      CALL STBSEAK  (JPCHAN,ZRDREF,KNPF,KPROF,KCHAN,KSAT,
     .              PEMSRG,PRDSCR,
     .              ZRDREF5,
     .              PDCM5,PWGHT5,PSUMCM5,
     .              PEMSRG5,PRDSCR5)
C      
C        
C     1. Construct the downwelling radiation table
C     --------------------------------------------
C
 100  CONTINUE
      DO 120 J=1,NCHAN
        JS=KPROF(J)
        ZPATH=XPATH(JS)
        ZX4=0.
        ZX6=0.
C       Last sample is singular (PI/2)
        PBS(J)=PBS(J)+ZRDREF(JPREF,J)
        ZRDREF(JPREF,J)=0.
        IF ((PTAUS5(J).GE.ZTAUMIN).AND.(PTAUS5(J).LE.ZTAUMAX)) THEN
          ZX1=1.-PTAUS5(J)
          ZXDEN=ZX1*ZX1
          DO 110 JR=1,JPREF-1
            ZTHETA=CAREFI(JR)/ZPATH
            ZX2=PTAUSZ5(JR,J)
            ZX3=1.-ZX2
            PRDDN(J)=PRDDN(J)+ZX3*ZX1*ZRDREF(JR,J)/ZXDEN
            ZX6=ZX6-ZTHETA*ZX2*ZRDREF(JR,J)*ZX1/ZXDEN
            ZX4=ZX4+ZX3*ZRDREF(JR,J)/ZXDEN
            ZRDREF(JR,J)=0.
 110      CONTINUE
          ZX4=ZX4+ZX6/PTAUS5(J)
          ZX6=0.
          PTAUS(J)=PTAUS(J)+PRDDN5(J)*ZX4
          ZX4=0.
        ELSE
          DO 111 JR=1,JPREF-1
            PRDDN(J)=PRDDN(J)+ZRDREF(JR,J)
            ZRDREF(JR,J)=0.
 111      CONTINUE
        ENDIF
 120  CONTINUE
C
      RETURN
      END
  
