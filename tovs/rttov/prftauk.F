      SUBROUTINE PRFTAUK(KNPF,KPROF,KNCHPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,
     *   XXM,XXW,XXO,SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)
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
C          *CALL* * PRFTAUK(KNPF,KPROF,KNCHPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,*
C          *   XXM,XXW,XXO,SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)*
C               *KNPF*  -  NUMBER OF PROFILES.
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES (*KNCHPF*)
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (=CHANS*PROFS USED)
C               *SQWVAP* - OUTPUT K OF SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQOZON* - OUTPUT K OF SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C               *SQQ*    - OUTPUT K OF SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *SQQA    - OUTPUT K OF SQWVAP*PATH
C               *SQQO*   - OUTPUT K OF SQRT(SEC(VIEW PATH AT SURF)*SQOZON
C               *XXM*    - INPUT K OF FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - INPUT K OF FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - INPUT K OF FUNCS OF PROFILE FOR OZONE CALC.
C               *SQWVA5* - INPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQOZO5* - INPUT SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C               *SQQ5*   - INPUT SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *SQQA5*  - INPUT SQWVAP*PATH
C               *SQQO5*  - INPUT SQRT(SEC(VIEW PATH AT SURF)*SQOZON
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
C           7/1/97   FOR VERSION 3, MODIFY WATER VAPOUR PREDICTORS
C           2/7/97   FOR VERSION 4, ADD FULL OZONE PROFILE
C          9/7/98   VERSION 5 CHANGES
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
      INTEGER, INTENT(IN) :: KNCHPF,KNPF
      REAL ZVAP(KNCHPF),ZUMT(KNCHPF),ZUMTP(KNCHPF)
      REAL ZUMW(KNCHPF),ZUMWP(KNCHPF)
      REAL ZDT(KNCHPF),ZDW(KNCHPF),ZDTDP(KNCHPF),ZDWDP(KNCHPF)
      REAL ZOZO(KNCHPF),ZUMTO(KNCHPF),ZUMTPO(KNCHPF)
      REAL ZUMO(KNCHPF),ZUMOP(KNCHPF)
      REAL ZDTO(KNCHPF),ZDO(KNCHPF),ZDTDPO(KNCHPF),ZDODP(KNCHPF)
      INTEGER KPROF(KNCHPF)
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE VARIABLES FOR TRANSMITTANCE CALCULATION.
C               --------- --------- --- ------------- -----------
 200  CONTINUE
C               FOR EACH PROFILE
C
      DO 240 JK=1,KNCHPF
           ZUMTO(JK)=0.
           ZUMT(JK)=0.
           ZUMTPO(JK)=0.
           ZUMTP(JK)=0.
           ZUMO(JK)=0.
           ZUMW(JK)=0.
           ZUMOP(JK)=0.
           ZUMWP(JK)=0.
 240  CONTINUE
C 
      DO 260 JL=JPLEV,1,-1
           DO 250 JK=1,KNCHPF
                JPK=KPROF(JK)
                ZDTO(JK)=0.
                ZDT(JK)=0.
                ZDO(JK)=0.
                ZDW(JK)=0.
                ZDTDP(JK)=0.
                ZDTDPO(JK)=0.
                ZDWDP(JK)=0.
                ZDODP(JK)=0.
C                
C     VARIABLES FOR OZONE TRANSMITTANCE
         ZA=XXO5(JL,JPK,1)*XXO5(JL,JPK,3)
         ZB=XXO5(JL,JPK,1)*SQQO5(JL,JPK)
         ZC=XXO5(JL,JPK,3)*SQQO5(JL,JPK)
         SQQO(JL,JK)=SQQO(JL,JK)+XPATH1(JPK)*XPATH1(JPK)*XXO(JL,JK,9)
         SQQO(JL,JK)=SQQO(JL,JK)+XPATH1(JPK)*XXO(JL,JK,8)
         SQQO(JL,JK)=SQQO(JL,JK)+XXO5(JL,JPK,3)*XXO(JL,JK,7)
         ZDO(JK)=ZDO(JK)+SQQO5(JL,JPK)*XXO(JL,JK,7)
         ZDTO(JK)=ZDTO(JK)+2.*ZB*XXO(JL,JK,6)
         SQQO(JL,JK)=SQQO(JL,JK)+XXO5(JL,JPK,1)**2*XXO(JL,JK,6)
         SQQO(JL,JK)=SQQO(JL,JK)+XXO5(JL,JPK,1)*XXO(JL,JK,5)
         ZDTO(JK)=ZDTO(JK)+SQQO5(JL,JPK)*XXO(JL,JK,5)
         ZUMOP(JK)=ZUMOP(JK)+(2./XPRES2(JL))*XXO(JL,JK,4)
         ZDO(JK)=ZDO(JK)+XXO(JL,JK,3)
         ZUMTPO(JK)=ZUMTPO(JK)+(2./XPRES2(JL))*XXO(JL,JK,2)
         ZDTO(JK)=ZDTO(JK)+XXO(JL,JK,1)
C     VARIABLES FOR WATER VAPOUR TRANSMITTANCE
         ZA=XXW5(JL,JPK,1)*XXW5(JL,JPK,3)
         ZB=XXW5(JL,JPK,1)*SQQ5(JL,JPK)
         ZC=XXW5(JL,JPK,3)*SQQ5(JL,JPK)
         IF(NRTTOV.LE.2)THEN    ! old predictors
           SQQ(JL,JK)=SQQ(JL,JK)+ZA*XXW(JL,JK,9)
           ZDT(JK)=ZDT(JK)+ZC*XXW(JL,JK,9)
           ZDW(JK)=ZDW(JK)+ZB*XXW(JL,JK,9)
           ZDW(JK)=ZDW(JK)+2.*ZC*XXW(JL,JK,8)
           SQQ(JL,JK)=SQQ(JL,JK)+XXW5(JL,JPK,3)**2*XXW(JL,JK,8)
         ELSE       ! new predictors
           SQQ(JL,JK)=SQQ(JL,JK)+XPATH1(JPK)*XPATH1(JPK)*XXW(JL,JK,9)
           SQQ(JL,JK)=SQQ(JL,JK)+XPATH1(JPK)*XXW(JL,JK,8)
         ENDIF
           SQQ(JL,JK)=SQQ(JL,JK)+XXW5(JL,JPK,3)*XXW(JL,JK,7)
           ZDW(JK)=ZDW(JK)+SQQ5(JL,JPK)*XXW(JL,JK,7)
           ZDT(JK)=ZDT(JK)+2.*ZB*XXW(JL,JK,6)
           SQQ(JL,JK)=SQQ(JL,JK)+XXW5(JL,JPK,1)**2*XXW(JL,JK,6)
           SQQ(JL,JK)=SQQ(JL,JK)+XXW5(JL,JPK,1)*XXW(JL,JK,5)
           ZDT(JK)=ZDT(JK)+SQQ5(JL,JPK)*XXW(JL,JK,5)
           ZUMWP(JK)=ZUMWP(JK)+(2./XPRES2(JL))*XXW(JL,JK,4)
           ZDW(JK)=ZDW(JK)+XXW(JL,JK,3)
           ZUMTP(JK)=ZUMTP(JK)+(2./XPRES2(JL))*XXW(JL,JK,2)
           ZDT(JK)=ZDT(JK)+XXW(JL,JK,1)
C
C               VARIABLES FOR MIXED GAS TRANSMITTANCES
           ZD=2.*XPATH1(JPK)/XPRES2(JL)
           ZDT(JK)=ZDT(JK)+XPATH1(JPK)*XXM(JL,JK,9)
           ZUMTP(JK)=ZUMTP(JK)+(2.*XPATH1(JPK)/XPRES2(JL))
     *                    *XXM(JL,JK,8)
           ZUMT(JK)=ZUMT(JK)+(XPATH1(JPK)/XPRES(JL))*XXM(JL,JK,7)
           ZUMTP(JK)=ZUMTP(JK)+(2.*XPATH(JPK)/XPRES2(JL))
     *                    *XXM(JL,JK,4)
           ZUMT(JK)=ZUMT(JK)+(XPATH(JPK)/XPRES(JL))*XXM(JL,JK,3)
           ZDT(JK)=ZDT(JK)+2.*XXM5(JL,JPK,1)*XXM(JL,JK,2)
           ZDT(JK)=ZDT(JK)+XPATH(JPK)*XXM(JL,JK,1)
C---------------
           SQOZON(JL,JK)=SQQO(JL,JK)*SQTPTH(JPK)
           SQWVAP(JL,JK)=SQQ(JL,JK)*SQTPTH(JPK)
           SQWVAP(JL,JK)=SQWVAP(JL,JK)+SQQA(JL,JK)*XPATH(JPK)
C
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
           ZDODP(JK)=XPRES(JL)*ZUMOP(JK)
           ZDODP(JK)=ZDODP(JK)+ZUMO(JK)
           ZDWDP(JK)=XPRES(JL)*ZUMWP(JK)
           ZDWDP(JK)=ZDWDP(JK)+ZUMW(JK)
           ZDO(JK)=ZDO(JK)+DPRES(JL)*ZDODP(JK)
           ZDW(JK)=ZDW(JK)+DPRES(JL)*ZDWDP(JK)
           ZDTDPO(JK)=XPRES(JL)*ZUMTPO(JK)
           ZDTDPO(JK)=ZDTDPO(JK)+ZUMTO(JK)
           ZDTDP(JK)=XPRES(JL)*ZUMTP(JK)
           ZDTDP(JK)=ZDTDP(JK)+ZUMT(JK)
           ZDT(JK)=ZDT(JK)+DPRES(JL)*ZDTDP(JK)
           ZDTO(JK)=ZDTO(JK)+DPRES(JL)*ZDTDPO(JK)
 250       CONTINUE
C 
           DO 252 JK=1,KNCHPF
                IF (JL.GT.1) THEN
                     OZON(JL,JK)=OZON(JL,JK)+0.5*ZDO(JK)
                     OZON(JL-1,JK)=OZON(JL-1,JK)+0.5*ZDO(JK)
                     WMIX(JL,JK)=WMIX(JL,JK)+0.5*ZDW(JK)
                     WMIX(JL-1,JK)=WMIX(JL-1,JK)+0.5*ZDW(JK)
                     TEMP(JL,JK)=TEMP(JL,JK)+0.5*ZDT(JK)
                     TEMP(JL,JK)=TEMP(JL,JK)+0.5*ZDTO(JK)
                     TEMP(JL-1,JK)=TEMP(JL-1,JK)+0.5*ZDT(JK)
                     TEMP(JL-1,JK)=TEMP(JL-1,JK)+0.5*ZDTO(JK)
                ELSE
                     OZON(JL,JK)=OZON(JL,JK)+ZDO(JK)
                     WMIX(JL,JK)=WMIX(JL,JK)+ZDW(JK)
                     TEMP(JL,JK)=TEMP(JL,JK)+ZDT(JK)
                     TEMP(JL,JK)=TEMP(JL,JK)+ZDTO(JK)
                ENDIF
 252       CONTINUE
 260  CONTINUE
C
C               CALCULATE LAYER WATER VAPOUR/OZONE
      DO 235 JK=1,KNCHPF
           ZOZO(JK)=0.
           ZVAP(JK)=0.
 235  CONTINUE
      DO 230 JL=JPLEV,2,-1
           DO 220 JK=1,KNCHPF
                JPK=KPROF(JK)
                ZOZO(JK)=(0.5/SQOZO5(JL,JPK))*SQOZON(JL,JK)
                OZON(JL,JK)=OZON(JL,JK)+0.5*DPRES(JL)*ZOZO(JK)
                OZON(JL-1,JK)=OZON(JL-1,JK)+0.5*DPRES(JL)*ZOZO(JK)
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
           ZOZO(JK)=(0.5/SQOZO5(1,JPK))*SQOZON(1,JK)
           OZON(1,JK)=OZON(1,JK)+DPRES(1)*ZOZO(JK)
           IF(NLEVW.GT.1)THEN
             ZVAP(JK)=ZVAP(JK)+(0.5/SQWVA5(1,JPK))*SQWVAP(1,JK)
           ELSE
             ZVAP(JK)=(0.5/SQWVA5(1,JPK))*SQWVAP(1,JK)
           ENDIF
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
