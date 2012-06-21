C......................................................................
C
      SUBROUTINE SSURFA (JPCHAN,PBS,PRDDN,PTAUS,KNPF,KPROF,KCHAN,KSAT,
     .                  PDCM,PWGHT,PSUMCM,PTAUSZ, 
     .                  PFMCV,PEMSRG,PEMSFM,PEMSEA,
     .                  PRDSCR,PRDSCF,PRDSC)
      
C......................................................................
C
C   Author: L. Phalippou
C   Revised: 30/03/95 Fast model
C......................................................................
C
C  Compute the sea surface contribution (rough+foam0
C.......................................................................
C
      USE YOMCHAN
      IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sprfvar.h"
#include "Sgeopth.h"
#include "Sgeosea.h"
#include "Sssmifrq.h"
C
C Input:
      INTEGER JPCHAN,KSAT,KNPF,KPROF(JPCHAN),KCHAN(JPCHAN)
      REAL PBS(JPCHAN),PRDDN(JPCHAN),PTAUS(JPCHAN)
C      
C Output:      
      REAL PDCM(JPNSL2,JPCHAN),PWGHT(JPNSL2,JPCHAN)
      REAL PSUMCM(JPCHAN),PTAUSZ(JPREF,JPCHAN)
      REAL PEMSRG(JPCHAN),PRDSCR(JPCHAN)
      REAL PEMSFM(JPCHAN),PRDSCF(JPCHAN)
      REAL PEMSEA(JPCHAN),PRDSC(JPCHAN)
      REAL PFMCV(JPCHAN)
C      
C Local:
      REAL ZWIND,ZFMCV1
      REAL ZPATH,Z1MTAUS
      REAL ZRDREF(JPREF,JPCHPF)
      REAL ZTAUMIN, ZTAUMAX
      INTEGER J,JS,JR
      DATA ZTAUMIN/0.0001/   ! Min transmittance 
      DATA ZTAUMAX/0.9999/   ! Max transmittance 
C
C......................................................................
C
C     1. Construct the downwelling radiation table
C     --------------------------------------------
C
 100  CONTINUE
      DO 120 J=1,NCHAN
        JS=KPROF(J)
        ZPATH=XPATH(JS)
        Z1MTAUS=1./(1.-PTAUS(J))
        IF ((PTAUS(J).GE.ZTAUMIN).AND.(PTAUS(J).LE.ZTAUMAX)) THEN
          DO 110 JR=1,JPREF-1
            PTAUSZ(JR,J)=PTAUS(J)**(CAREFI(JR)/ZPATH)
            ZRDREF(JR,J)=PRDDN(J)*(1.-PTAUSZ(JR,J))*Z1MTAUS
 110      CONTINUE
        ELSE
          DO 111 JR=1,JPREF-1
            ZRDREF(JR,J)=PRDDN(J)
            PTAUSZ(JR,J)=0.
 111      CONTINUE
        ENDIF
C       Last sample is singular (PI/2)
        ZRDREF(JPREF,J)=PBS(J)
        PTAUSZ(JPREF,J)=0.
 120  CONTINUE 
C
C 
C     2. RT at the sea surface (Rough sea)
C     ------------------------
C     
 200  CONTINUE
      CALL STBSEA (JPCHAN,ZRDREF,KNPF,KPROF,KCHAN,KSAT,
     .            PDCM,PWGHT,PSUMCM,
     .            PEMSRG,PRDSCR)
C      
C     3.Sea Foam Emissivities
C     -----------------------
  300  CONTINUE
       DO J=1,NCHAN
         PEMSFM(J)=1.
       ENDDO
C
C     4.Budget rough sea + foam      
C     -------------------------
  400  CONTINUE
       DO J=1,NCHAN
         JS=KPROF(J)
         ZWIND=SURFW(JS)
C        Foam cover from Monahan,
C        J.Physical Oceano.,dec1980,Vol10,pp 2094-2099
         PFMCV(J)=2.95E-6*ZWIND**3.52
         ZFMCV1=1.-PFMCV(J)
         PEMSEA(J)=PEMSRG(J)*ZFMCV1+ PEMSFM(J)*PFMCV(J)
         PRDSCF(J)=(1.-PEMSFM(J))*PRDDN(J)*PFMCV(J)
         PRDSC(J)= PRDSCR(J)*ZFMCV1+PRDSCF(J)*PFMCV(J)       
       ENDDO    
C
      RETURN
      END
  
