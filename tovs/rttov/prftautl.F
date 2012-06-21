      SUBROUTINE PRFTAUTL(KNPF,SQWVAP,SQQ,XXM,XXW,XXO,
     *                         SQWVA5,SQQ5,XXM5,XXW5,XXO5)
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
C          *CALL* *PRFTAUTL(KNPF,SQWVAP,MSQQ,XXM,XXW,XXO,*
C                             *SQWVA5,SQQ5,XXM5,XXW5,XXO5)*
C               *KNPF*  -  NUMBER OF PROFILES.
C               *SQWVAP* - OUTPUT TL OF SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ*    - OUTPUT TL OF SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *XXM*    - OUTPUT TL OF FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - OUTPUT TL OF FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - OUTPUT TL OF FUNCS OF PROFILE FOR OZONE CALC.
C               *SQWVA5* - INPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ5*   - INPUT SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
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
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*        TO BE ADDED
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfcon.h"
#include "prfref.h"
#include "prfvartl.h"
#include "geopth.h"
#include "xxtautl.h"
C
      REAL ZVAP(JPPF),ZUMT(JPPF),ZUMTP(JPPF),ZUMW(JPPF),ZUMWP(JPPF)
      REAL ZDT(JPPF),ZDW(JPPF),ZDTDP(JPPF),ZDWDP(JPPF)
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
C               CALCULATE LAYER WATER VAPOUR
           ZVAP(JK)=DPRES(1)*WMIX(1,JK)
           SQWVAP(1,JK)=0.5*ZVAP(JK)/SQWVA5(1,JK)       !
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
 220       CONTINUE
 230  CONTINUE
C
      DO 240 JK=1,KNPF
           ZUMT(JK)=0.
           ZUMTP(JK)=0.
           ZUMW(JK)=0.
           ZUMWP(JK)=0.
 240  CONTINUE
      DO 260 JL=1,JPLEV
           DO 250 JK=1,KNPF
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZDT(JK)=TEMP(JL,JK)                               !
                IF (JL.GT.1) ZDT(JK)=0.5*(ZDT(JK)+TEMP(JL-1,JK))  !
                ZDW(JK)=WMIX(JL,JK)                               !
                IF (JL.GT.1) ZDW(JK)=0.5*(ZDW(JK)+WMIX(JL-1,JK))  !
                ZDTDP(JK)=ZDT(JK)*DPRES(JL)
                ZUMT(JK)=ZUMT(JK)+ZDTDP(JK)
                ZUMTP(JK)=ZUMTP(JK)+ZDTDP(JK)*XPRES(JL)
                ZDWDP(JK)=ZDW(JK)*DPRES(JL)
                ZUMW(JK)=ZUMW(JK)+ZDWDP(JK)
                ZUMWP(JK)=ZUMWP(JK)+ZDWDP(JK)*XPRES(JL)
C
                SQQ(JL,JK)=SQWVAP(JL,JK)*SQTPTH(JK)
C
C               VARIABLES FOR MIXED GAS TRANSMITTANCES
                XXM(1,JL,JK)=ZDT(JK)*XPATH(JK)
                XXM(2,JL,JK)=ZDT(JK)*2.*XXM5(1,JL,JK)             !
                XXM(3,JL,JK)=(ZUMT(JK)/XPRES(JL))*XPATH(JK)
                XXM(4,JL,JK)=(2.*ZUMTP(JK)/XPRES2(JL))*XPATH(JK)
                XXM(5,JL,JK)=0.                                   !
                XXM(6,JL,JK)=0.                                   !
                XXM(7,JL,JK)=(ZUMT(JK)/XPRES(JL))*XPATH1(JK)
                XXM(8,JL,JK)=(2.*ZUMTP(JK)/XPRES2(JL))*XPATH1(JK)
                XXM(9,JL,JK)=ZDT(JK)*XPATH1(JK)
C               VARIABLES FOR WATER VAPOUR TRANSMITTANCE
                XXW(1,JL,JK)=ZDT(JK)
                XXW(2,JL,JK)=2.*ZUMTP(JK)/XPRES2(JL)
                XXW(3,JL,JK)=ZDW(JK)
                XXW(4,JL,JK)=2.*ZUMWP(JK)/XPRES2(JL)
                XXW(5,JL,JK)=ZDT(JK)*SQQ5(JL,JK)+
     *                       XXW5(1,JL,JK)*SQQ(JL,JK)             !
                XXW(6,JL,JK)=XXW5(1,JL,JK)*(XXW5(1,JL,JK)*SQQ(JL,JK)+
     *                       2.*ZDT(JK)*SQQ5(JL,JK))              !
                XXW(7,JL,JK)=ZDW(JK)*SQQ5(JL,JK)+
     *                       XXW5(3,JL,JK)*SQQ(JL,JK)             !
                XXW(8,JL,JK)=XXW5(3,JL,JK)*(XXW5(3,JL,JK)*SQQ(JL,JK)+
     *                       2.*ZDW(JK)*SQQ5(JL,JK))              !
                XXW(9,JL,JK)=(ZDW(JK)*XXW5(1,JL,JK)+ZDT(JK)*
     *                        XXW5(3,JL,JK))*SQQ5(JL,JK) + SQQ(JL,JK)*
     *                        XXW5(1,JL,JK)*XXW5(3,JL,JK)         !
 250       CONTINUE
 260  CONTINUE
C
C               VARIABLES FOR OZONE TRANSMITTANCE
      DO 270 JK=1,KNPF
           XXO(2,JK)=TOTO(JK)/223.                      !
           XXO(1,JK)=-XXO(2,JK)                         !
 270  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



