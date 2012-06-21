      SUBROUTINE SSSMINT(PROF,
     *                  KNPF,KLENPF,PANGI,PANGA,
     *                  KCHAN,KPROF,JPCHAN2,
     *                  PTA,PQUP,PCLS,PCLSS,PCLT,PCLB,
     *                  PSP,PST,PSTA,PSQ,KSAT,
     *                  PTBCL)
C
C**** *SSMINT* - INTERFACE BETWEEN CONTROL VARIABLE AND RTSSMI.
C
C     PURPOSE.
C     --------
C          INTERFACE THE CONTROL VARIABLE WITH THE RT FAST MODEL
C
C**   INTERFACE.
C     ----------
C          *CALL* *SSMINT (PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,*
C    *                 KCHAN,KPROF,JPCHAN2,PRD,PTB,KSAT)    *
C               *PROF*  -  INPUT PROFILE VECTORS (CONTROL VARIABLE)
C                          DIMENSION (*KLENPF,KNPF*)
C                    EACH VECTOR:
C                    1-JPNXQ: LN(SPECIFIC HUMIDITY IN G/G) AT THE JPNXQ
C                            LOWEST STD PRESS LEVELS
C                    JPNXQ+1: SURFACE WIND SPEED (10 M)
C                    JPNXQ+2: LIQUID WATER PATH (KG/M2)
C
C               *PTA* - TEMPERATURE PROFILE *K*
C               *PQUP*- SPECIFIC HUMIDITY IN G/G FOR THE UPPER LEVELS
C                       (LEVEL 1 TO JPNXQ-1) AT STD PRESS LEVELS
C               *PCLS* - CLOUD LIQUID WATER STRUCTURE (NORMALIZED)
C                        AT STD PRESS LEVELS
C               *PCLSS* - CLOUD LIQUID WATER STRUCTURE (NORMALIZED)
C                         AT THE SURFACE
C               *PCLT* - CLOUD TOP PRESSURE *MB*
C               *PCLB* - CLOUD BOTTOM PRESSURE *MB*
C               *PSP* - SURFACE PRESSURE *MB*
C               *PST* - SURFACE SKIN TEMPERATURE IN *K*
C               *PSTA* - SURFACE ATMOSPHERIC TEMPERATURE IN *K*
C               *PSQ* - SPECIFIC HUMIDITY IN G/G AT SURFACE LEVEL
C
C               *KNPF*  -  INPUT NUMBER OF PROFILE VECTORS
C               *KLENPF* - INPUT LENGTH OF EACH PROFILE VECTOR
C               *PANGI* -  INPUT SATELLITE NADIR ANGLES (*KNPF*)
C               *PANGA* -  INPUT SATELLITE AZIMUTH ANGLES (*KNPF*)
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES (*JPCHAN2*)
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES (*JPCHAN2*)
C               *JPCHAN2* - INPUT NUMBER OF RADIANCES 
C               *KSAT* -   INPUT SATELLITE INDEX
C
C               *PTBCL*  -   OUTPUT ARRAY OF BRIGHTNESS TEMPS IN K (*JPCHAN2*)
C
C     EXTERNALS.
C     ----------
C          *RTSSMI*
C
C     REFERENCE.
C     ----------
C
C     AUTHOR.
C     -------
C          L.PHALIPPOU      *ECMWF*        25/04/95
C
      IMPLICIT NONE
C
#include "Scparam.h"
#include "dimens.h"
#include "level.h"
#include "Sprfcon.h"
C
C Inputs
      INTEGER KLENPF,KNPF,JPCHAN2
C      
      REAL PROF(KLENPF,KNPF)
      REAL PANGI(KNPF),PANGA(KNPF)
      REAL PTA(JPLEV,KNPF), PQUP(JPLEV-JPNXQ,KNPF)
      REAL PCLS(JPLEV,KNPF), PCLSS(KNPF), PCLT(KNPF), PCLB(KNPF)
      REAL PSP(KNPF),PST(KNPF),PSTA(KNPF),PSQ(KNPF)
C      
      INTEGER KCHAN(JPCHAN2),KPROF(JPCHAN2),KSAT
      REAL PTBCL(JPCHAN2)
C
      REAL ZANGA(JPPF),ZANGS(JPPF)
      INTEGER ICLD(JPPF),ISURF(JPPF)
C      
      REAL ZAV(JPLAPF,JPNAV,JPPF), ZSAV(JPNSAV,JPPF)
      REAL ZSSV(JPNSSV,JPPF), ZCV(JPNCV,JPPF)
C
      REAL ZRD(JPCHPF), ZTB(JPCHPF), ZRDOV(JPCHPF,JPLEV)
      REAL ZRDO(JPCHPF), ZRDCL(JPCHPF)
      REAL ZTAU(JPCHPF,JPLEV), ZTAUS(JPCHPF)
      REAL ZRDUP(JPCHPF), ZRDDN(JPCHPF)
      REAL ZEMSEA(JPCHPF), ZRDSC(JPCHPF)
C
      INTEGER ILAPF,INAV,INSAV,INSSV,INCV
      INTEGER J,JK,IQOFF
C            
C...................................................................
C
      DO 10 J=1,KNPF
           ZANGA(J)=0.
           ZANGS(J)=0.
           ICLD(J)=0
           ISURF(J)=0
 10   CONTINUE
C
      ILAPF=JPLAPF
      INAV=JPNAV
      INSAV=JPNSAV
      INSSV=JPNSSV
      INCV=JPNCV
C
C     SET THE ATMOSPHERIC PROFILE
      IQOFF=JPLEV-JPNXQ
      DO 40 JK=1,KNPF
           DO 20 J=1,ILAPF
                ZAV(J,1,JK)=PTA(J,JK)
                ZAV(J,3,JK)=0.
                ZAV(J,4,JK)=0.
                IF (XPRES(J).LE.PCLB(JK).AND.XPRES(J).GE.PCLT(JK))
     *            ZAV(J,4,JK)=PCLS(J,JK)*PROF(JPNXQ+2,JK)
 20        CONTINUE
           DO 30 J=1,JPNXQ
                ZAV(J+IQOFF,2,JK)=EXP(PROF(J,JK))
 30        CONTINUE
           DO 31 J=1,IQOFF
                ZAV(J,2,JK)=PQUP(J,JK)
 31        CONTINUE
 40   CONTINUE
C 
C SET THE SURFACE VARIABLES
      DO 50 JK=1,KNPF
           ZSAV(1,JK)=PSP(JK)
           ZSAV(2,JK)=PROF(JPNXQ+1,JK)
           ZSAV(3,JK)=0.
           ZSAV(4,JK)=PSTA(JK)
           ZSAV(5,JK)=PSQ(JK)
           ZSAV(6,JK)=0.
           ZSAV(7,JK)=PCLSS(JK)*PROF(JPNXQ+2,JK)
C           
           ZSSV(1,JK)=PST(JK)
           ZSSV(2,JK)=0.
           ZSSV(3,JK)=0.
           ZSSV(4,JK)=0.
           ZSSV(5,JK)=0.
           ZSSV(6,JK)=1.
C           
           ZCV(1,JK)=0.
           ZCV(2,JK)=PCLT(JK)
           ZCV(3,JK)=PCLB(JK)
           ZCV(4,JK)=0.
50    CONTINUE
C
C      
      CALL SRTSSMI(KNPF,ILAPF,INAV,INSAV,INSSV,INCV,
     *            XPRES,PANGI,PANGA,ZANGS,ZANGA,ICLD,ISURF,
     *            KSAT,JPCHAN2,KCHAN,KPROF,
     *            ZAV,ZSAV,ZSSV,ZCV,
     *            ZRD,ZTB,ZRDOV,ZRDO,ZRDCL,PTBCL,
     *            ZTAU,ZTAUS,
     *            ZEMSEA,ZRDUP,ZRDDN,ZRDSC)
C
      RETURN
      END



