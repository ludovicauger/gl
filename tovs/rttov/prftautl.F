      SUBROUTINE PRFTAUTL(KNPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,
     *                  SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5,
     *                  XPATH,XPATH1,SQTPTH,
     *                  TEMP,WMIX,OZON)
C
C**** *PRFTAUTL* - TL OF STORE PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE TO
C          TO CALCULATE AND STORE THE PROFILE VARIABLES REQUIRED
C          IN SUBSEQUENT TRANSMITTANCE CALCULATIONS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRFTAUTL(KNPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,*
C     *      * SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)*
C               *KNPF*  -  NUMBER OF PROFILES.
C               *SQWVAP* - OUTPUT TL OF SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQOZON* - OUTPUT TL OF SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C               *SQQ*    - OUTPUT TL OF SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *SQQA*   - OUTPUT TL OF SQWVAP*PATH
C               *SQQO*   - OUTPUT TL OF SQRT(SEC(VIEW PATH AT SURF)*SQOZON
C               *XXM*    - OUTPUT TL OF FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - OUTPUT TL OF FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - OUTPUT TL OF FUNCS OF PROFILE FOR OZONE CALC.
C               *SQWVA5* - INPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQOZO5* - INPUT SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C               *SQQ5*   - INPUT SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *SQQA*   - INPUT SQWVAP*PATH
C               *SQQO5*  - INPUT SQRT(SEC(VIEW PATH AT SURF)*SQOZON
C               *XXM5*   - INPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW5*   - INPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO5*   - INPUT FUNCS OF PROFILE FOR OZONE CALC.
C          TAKES INPUT FROM *COMMON*S * /PRFVAR/, /GEOPTH/, /PRFVARTL/ *.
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
C          13/8/92.  FOR VERSION 2.  MOVE OUTPUTS TO ARGUMENTS.
C           7/1/97   VERSION 3. MODIFY WATER VAPOUR PREDICTORS
C           2/7/97   VERSION 4. ADD FULL OZONE PREDICTORS
C           9/7/98   VERSION 5. 
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*        TO BE ADDED
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfcon.h"
#include "prfref.h"
#include "xxtautl.h"
      REAL XPATH(JPPF),XPATH1(JPPF),SQTPTH(JPPF)
      REAL TEMP(JPLEV,JPPF),WMIX(JPLEV,JPPF),OZON(JPLEV,JPPF)
C
      INTEGER, INTENT(IN) :: KNPF
      REAL ZOZO(KNPF),ZUMTO(KNPF),ZUMTPO(KNPF),ZUMO(KNPF),ZUMOP(KNPF)
      REAL ZDTO(KNPF),ZDO(KNPF),ZDTDPO(KNPF),ZDODP(KNPF)
      REAL ZVAP(KNPF),ZUMT(KNPF),ZUMTP(KNPF),ZUMW(KNPF),ZUMWP(KNPF)
      REAL ZDT(KNPF),ZDW(KNPF),ZDTDP(KNPF),ZDWDP(KNPF)
C
C     -----------------------------------------------------------------
C*         1.   INTERPOLATE PROFILE TO TRANSMITTANCE P-LEVELS.
C               ----------- ------- -- ------------- --------
 100  CONTINUE
C          NOT REQUIRED YET.  INPUT, TRANS AND RT P-LEVELS ALL SAME
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE VARIABLES FOR TRANSMITTANCE CALCULATION.
C               --------- --------- --- ------------- -----------
 200  CONTINUE
C               FOR EACH PROFILE
      DO 210 JK=1,KNPF
C               CALCULATE LAYER WATER VAPOUR/OZONE
           ZVAP(JK)=DPRES(1)*WMIX(1,JK)
           SQWVAP(1,JK)=0.5*ZVAP(JK)/SQWVA5(1,JK)       !
           ZOZO(JK)=DPRES(1)*OZON(1,JK)
           SQOZON(1,JK)=0.5*ZOZO(JK)/SQOZO5(1,JK)       !
 210  CONTINUE
      DO 230 JL=2,JPLEV
           DO 220 JK=1,KNPF
                IF (JL.LE.NLEVW) THEN
                  ZVAP(JK)=ZVAP(JK)+DPRES(JL)*0.5*
     *                                  (WMIX(JL,JK)+WMIX(JL-1,JK))
                ELSE
                  ZVAP(JK)=DPRES(JL)*0.5*(WMIX(JL,JK)+WMIX(JL-1,JK))
                ENDIF
                SQWVAP(JL,JK)=0.5*ZVAP(JK)/SQWVA5(JL,JK)     !
                ZOZO(JK)=DPRES(JL)*0.5*(OZON(JL,JK)+OZON(JL-1,JK))
                SQOZON(JL,JK)=0.5*ZOZO(JK)/SQOZO5(JL,JK)     !
 220       CONTINUE
 230  CONTINUE
C
      DO 240 JK=1,KNPF
           ZUMT(JK)=0.
           ZUMTP(JK)=0.
           ZUMW(JK)=0.
           ZUMWP(JK)=0.
           ZUMTO(JK)=0.
           ZUMTPO(JK)=0.
           ZUMO(JK)=0.
           ZUMOP(JK)=0.
 240  CONTINUE
      DO 260 JL=1,JPLEV
           DO 250 JK=1,KNPF
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZDT(JK)=TEMP(JL,JK)                               !
                ZDTO(JK)=TEMP(JL,JK)                               !
                IF (JL.GT.1) ZDT(JK)=0.5*(ZDT(JK)+TEMP(JL-1,JK))  !
                IF (JL.GT.1) ZDTO(JK)=0.5*(ZDTO(JK)+TEMP(JL-1,JK))  !
                ZDW(JK)=WMIX(JL,JK)                               !
                ZDO(JK)=OZON(JL,JK)                               !
                IF (JL.GT.1) ZDW(JK)=0.5*(ZDW(JK)+WMIX(JL-1,JK))  !
                IF (JL.GT.1) ZDO(JK)=0.5*(ZDO(JK)+OZON(JL-1,JK))  !
                ZDTDP(JK)=ZDT(JK)*DPRES(JL)
                ZDTDPO(JK)=ZDTO(JK)*DPRES(JL)
                ZUMT(JK)=ZUMT(JK)+ZDTDP(JK)
                ZUMTO(JK)=ZUMTO(JK)+ZDTDPO(JK)
                ZUMTP(JK)=ZUMTP(JK)+ZDTDP(JK)*XPRES(JL)
                ZUMTPO(JK)=ZUMTPO(JK)+ZDTDPO(JK)*XPRES(JL)
                ZDWDP(JK)=ZDW(JK)*DPRES(JL)
                ZDODP(JK)=ZDO(JK)*DPRES(JL)
                ZUMW(JK)=ZUMW(JK)+ZDWDP(JK)
                ZUMWP(JK)=ZUMWP(JK)+ZDWDP(JK)*XPRES(JL)
                ZUMO(JK)=ZUMO(JK)+ZDODP(JK)
                ZUMOP(JK)=ZUMOP(JK)+ZDODP(JK)*XPRES(JL)
C
                SQQ(JL,JK)=SQWVAP(JL,JK)*SQTPTH(JK)
                SQQA(JL,JK)=SQWVAP(JL,JK)*XPATH(JK)
                SQQO(JL,JK)=SQOZON(JL,JK)*SQTPTH(JK)
C
C               VARIABLES FOR MIXED GAS TRANSMITTANCES
                XXM(JL,JK,1)=ZDT(JK)*XPATH(JK)
                XXM(JL,JK,2)=ZDT(JK)*2.*XXM5(JL,JK,1)             !
                XXM(JL,JK,3)=(ZUMT(JK)/XPRES(JL))*XPATH(JK)
                XXM(JL,JK,4)=(2.*ZUMTP(JK)/XPRES2(JL))*XPATH(JK)
                XXM(JL,JK,5)=0.                                   !
                XXM(JL,JK,6)=0.                                   !
                XXM(JL,JK,7)=(ZUMT(JK)/XPRES(JL))*XPATH1(JK)
                XXM(JL,JK,8)=(2.*ZUMTP(JK)/XPRES2(JL))*XPATH1(JK)
                XXM(JL,JK,9)=ZDT(JK)*XPATH1(JK)
C                
C               VARIABLES FOR WATER VAPOUR TRANSMITTANCE
                XXW(JL,JK,1)=ZDT(JK)
                XXW(JL,JK,2)=2.*ZUMTP(JK)/XPRES2(JL)
                XXW(JL,JK,3)=ZDW(JK)
                XXW(JL,JK,4)=2.*ZUMWP(JK)/XPRES2(JL)
                XXW(JL,JK,5)=ZDT(JK)*SQQ5(JL,JK)+
     *                       XXW5(JL,JK,1)*SQQ(JL,JK)             !
                XXW(JL,JK,6)=XXW5(JL,JK,1)*(XXW5(JL,JK,1)*SQQ(JL,JK)+
     *                       2.*ZDT(JK)*SQQ5(JL,JK))              !
                XXW(JL,JK,7)=ZDW(JK)*SQQ5(JL,JK)+
     *                       XXW5(JL,JK,3)*SQQ(JL,JK)             !
                IF(NRTTOV.LE.2)THEN     ! old predictors
                XXW(JL,JK,8)=XXW5(JL,JK,3)*(XXW5(JL,JK,3)*SQQ(JL,JK)+
     *                       2.*ZDW(JK)*SQQ5(JL,JK))              !
                XXW(JL,JK,9)=(ZDW(JK)*XXW5(JL,JK,1)+ZDT(JK)*
     *                        XXW5(JL,JK,3))*SQQ5(JL,JK) + SQQ(JL,JK)*
     *                        XXW5(JL,JK,1)*XXW5(JL,JK,3)         !
                ELSE    ! new predictors
                XXW(JL,JK,8)=SQQ(JL,JK)*XPATH1(JK)
                XXW(JL,JK,9)=SQQ(JL,JK)*XPATH1(JK)*XPATH1(JK)
                ENDIF
C                
C               VARIABLES FOR OZONE TRANSMITTANCES
                XXO(JL,JK,1)=ZDTO(JK)
                XXO(JL,JK,2)=2.*ZUMTPO(JK)/XPRES2(JL)
                XXO(JL,JK,3)=ZDO(JK)
                XXO(JL,JK,4)=2.*ZUMOP(JK)/XPRES2(JL)
                XXO(JL,JK,5)=ZDTO(JK)*SQQO5(JL,JK)+
     *                       XXO5(JL,JK,1)*SQQO(JL,JK)             !
                XXO(JL,JK,6)=XXO5(JL,JK,1)*(XXO5(JL,JK,1)*SQQO(JL,JK)+
     *                       2.*ZDTO(JK)*SQQO5(JL,JK))              !
                XXO(JL,JK,7)=ZDO(JK)*SQQO5(JL,JK)+
     *                       XXO5(JL,JK,3)*SQQO(JL,JK)             !
                XXO(JL,JK,8)=SQQO(JL,JK)*XPATH1(JK)
                XXO(JL,JK,9)=SQQO(JL,JK)*XPATH1(JK)*XPATH1(JK)
 250       CONTINUE
 260  CONTINUE
C
C
C     -----------------------------------------------------------------
C
      RETURN
      END
