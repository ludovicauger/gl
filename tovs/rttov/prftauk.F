      SUBROUTINE PRFTAUK(KNPF,KPROF,KNCHPF,SQWVAP,SQQ,XXM,XXW,XXO,
     *                                     SQWVA5,SQQ5,XXM5,XXW5,XXO5)
C
C**** *PRFTAUK* - K OF STORE PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE TO
C          TO CALCULATE AND STORE THE PROFILE VARIABLES REQUIRED
C          IN SUBSEQUENT TRANSMITTANCE CALCULATIONS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRFTAUK(KNPF,KPROF,KNCHPF,SQWVAP,SQQ,XXM,XXW,XXO,*
C                                         *SQWVA5,SQQ5,XXM5,XXW5,XXO5)*
C               *KNPF*  -  NUMBER OF PROFILES.
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES (*KNCHPF*)
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (=CHANS*PROFS USED)
C               *SQWVAP* - INPUT K OF SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ*    - INPUT K OF SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *XXM*    - INPUT K OF FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - INPUT K OF FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - INPUT K OF FUNCS OF PROFILE FOR OZONE CALC.
C               *SQWVA5* - INPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ5*   - INPUT SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *XXM5*   - INPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW5*   - INPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO5*   - INPUT FUNCS OF PROFILE FOR OZONE CALC.
C          PUTS OUTPUT IN *COMMON/PRFVARK/ *.
C          ALSO INPUT FROM *COMMON*S * /PRFVAR/, /GEOPTH/.*
C
C     METHOD.
C     -------
C          SEE REFERENCE.
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        09/04/91.
C
C     MODIFICATIONS.
C     --------------
C          13/8/92.  FOR VERSION 2.  MOVE INPUTS TO ARGUMENTS.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*        TO BE ADDED
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfcon.h"
#include "prfref.h"
#include "prfvark.h"
#include "geopth.h"
#include "xxtauk.h"
C
      REAL ZVAP(NJPCHPF),ZUMT(NJPCHPF),ZUMTP(NJPCHPF)
      REAL ZUMW(NJPCHPF),ZUMWP(NJPCHPF)
      REAL ZDT(NJPCHPF),ZDW(NJPCHPF),ZDTDP(NJPCHPF),ZDWDP(NJPCHPF)
      INTEGER KPROF(*)
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE VARIABLES FOR TRANSMITTANCE CALCULATION.
C               --------- --------- --- ------------- -----------
 200  CONTINUE
C               FOR EACH PROFILE
C
C               VARIABLES FOR OZONE TRANSMITTANCE
      DO 270 JK=1,KNCHPF
           XXO(2,JK)=XXO(2,JK)-XXO(1,JK)                !
           TOTO(JK)=XXO(2,JK)/223.                      !
 270  CONTINUE
C
      DO 240 JK=1,KNCHPF
           ZUMT(JK)=0.
           ZUMTP(JK)=0.
           ZUMW(JK)=0.
           ZUMWP(JK)=0.
 240  CONTINUE
      DO 260 JL=JPLEV,1,-1
           DO 250 JK=1,KNCHPF
                JPK=KPROF(JK)
                ZDT(JK)=0.
                ZDW(JK)=0.
                ZDTDP(JK)=0.
                ZDWDP(JK)=0.
C               VARIABLES FOR WATER VAPOUR TRANSMITTANCE
                ZA=XXW5(1,JL,JPK)*XXW5(3,JL,JPK)
                ZB=XXW5(1,JL,JPK)*SQQ5(JL,JPK)
                ZC=XXW5(3,JL,JPK)*SQQ5(JL,JPK)
                SQQ(JL,JK)=SQQ(JL,JK)+ZA*XXW(9,JL,JK)
                ZDT(JK)=ZDT(JK)+ZC*XXW(9,JL,JK)
                ZDW(JK)=ZDW(JK)+ZB*XXW(9,JL,JK)
                ZDW(JK)=ZDW(JK)+2.*ZC*XXW(8,JL,JK)
                SQQ(JL,JK)=SQQ(JL,JK)+XXW5(3,JL,JPK)**2*XXW(8,JL,JK)
                SQQ(JL,JK)=SQQ(JL,JK)+XXW5(3,JL,JPK)*XXW(7,JL,JK)
                ZDW(JK)=ZDW(JK)+SQQ5(JL,JPK)*XXW(7,JL,JK)
                ZDT(JK)=ZDT(JK)+2.*ZB*XXW(6,JL,JK)
                SQQ(JL,JK)=SQQ(JL,JK)+XXW5(1,JL,JPK)**2*XXW(6,JL,JK)
                SQQ(JL,JK)=SQQ(JL,JK)+XXW5(1,JL,JPK)*XXW(5,JL,JK)
                ZDT(JK)=ZDT(JK)+SQQ5(JL,JPK)*XXW(5,JL,JK)
                ZUMWP(JK)=ZUMWP(JK)+(2./XPRES2(JL))*XXW(4,JL,JK)
                ZDW(JK)=ZDW(JK)+XXW(3,JL,JK)
                ZUMTP(JK)=ZUMTP(JK)+(2./XPRES2(JL))*XXW(2,JL,JK)
                ZDT(JK)=ZDT(JK)+XXW(1,JL,JK)
C
C               VARIABLES FOR MIXED GAS TRANSMITTANCES
                ZD=2.*XPATH1(JPK)/XPRES2(JL)
                ZDT(JK)=ZDT(JK)+XPATH1(JPK)*XXM(9,JL,JK)
                ZUMTP(JK)=ZUMTP(JK)+(2.*XPATH1(JPK)/XPRES2(JL))
     *                    *XXM(8,JL,JK)
                ZUMT(JK)=ZUMT(JK)+(XPATH1(JPK)/XPRES(JL))*XXM(7,JL,JK)
                ZUMTP(JK)=ZUMTP(JK)+(2.*XPATH(JPK)/XPRES2(JL))
     *                    *XXM(4,JL,JK)
                ZUMT(JK)=ZUMT(JK)+(XPATH(JPK)/XPRES(JL))*XXM(3,JL,JK)
                ZDT(JK)=ZDT(JK)+2.*XXM5(1,JL,JPK)*XXM(2,JL,JK)
                ZDT(JK)=ZDT(JK)+XPATH(JPK)*XXM(1,JL,JK)
C
                SQWVAP(JL,JK)=SQQ(JL,JK)*SQTPTH(JPK)
C
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZDWDP(JK)=XPRES(JL)*ZUMWP(JK)
                ZDWDP(JK)=ZDWDP(JK)+ZUMW(JK)
                ZDW(JK)=ZDW(JK)+DPRES(JL)*ZDWDP(JK)
                ZDTDP(JK)=XPRES(JL)*ZUMTP(JK)
                ZDTDP(JK)=ZDTDP(JK)+ZUMT(JK)
                ZDT(JK)=ZDT(JK)+DPRES(JL)*ZDTDP(JK)
 250       CONTINUE
           DO 252 JK=1,KNCHPF
                IF (JL.GT.1) THEN
                     WMIX(JL,JK)=WMIX(JL,JK)+0.5*ZDW(JK)
                     WMIX(JL-1,JK)=WMIX(JL-1,JK)+0.5*ZDW(JK)
                     TEMP(JL,JK)=TEMP(JL,JK)+0.5*ZDT(JK)
                     TEMP(JL-1,JK)=TEMP(JL-1,JK)+0.5*ZDT(JK)
                ELSE
                     WMIX(JL,JK)=WMIX(JL,JK)+ZDW(JK)
                     TEMP(JL,JK)=TEMP(JL,JK)+ZDT(JK)
                ENDIF
 252       CONTINUE
 260  CONTINUE
C
C               CALCULATE LAYER WATER VAPOUR
      DO 235 JK=1,KNCHPF
           ZVAP(JK)=0.
 235  CONTINUE
      DO 230 JL=JPLEV,2,-1
           DO 220 JK=1,KNCHPF
                JPK=KPROF(JK)
                IF (JL.LT.NLEVW) THEN
                    ZVAP(JK)=ZVAP(JK)+(0.5/SQWVA5(JL,JPK))*SQWVAP(JL,JK)
                    WMIX(JL,JK)=WMIX(JL,JK)+0.5*DPRES(JL)*ZVAP(JK)
                    WMIX(JL-1,JK)=WMIX(JL-1,JK)+0.5*DPRES(JL)*ZVAP(JK)
                ELSE
                    ZVAP(JK)=(0.5/SQWVA5(JL,JPK))*SQWVAP(JL,JK)
                    WMIX(JL,JK)=WMIX(JL,JK)+0.5*DPRES(JL)*ZVAP(JK)
                    WMIX(JL-1,JK)=WMIX(JL-1,JK)+0.5*DPRES(JL)*ZVAP(JK)
                ENDIF
 220       CONTINUE
 230  CONTINUE
      DO 210 JK=1,KNCHPF
           JPK=KPROF(JK)
           ZVAP(JK)=ZVAP(JK)+(0.5/SQWVA5(1,JPK))*SQWVAP(1,JK)
           WMIX(1,JK)=WMIX(1,JK)+DPRES(1)*ZVAP(JK)
 210  CONTINUE
C
C     -----------------------------------------------------------------
C*         1.   INTERPOLATE PROFILE TO TRANSMITTANCE P-LEVELS.
C               ----------- ------- -- ------------- --------
 100  CONTINUE
C          NOT REQUIRED YET.  INPUT, TRANS AND RT P-LEVELS ALL SAME
C
C     -----------------------------------------------------------------
C
      RETURN
      END



