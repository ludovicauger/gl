      SUBROUTINE SPRFTAU(KNPF,KLAPF,PSQWV,PSQQ,
     *                  PXXM,PXXW,PXXO,PXXCW,KFLCW)
C
C**** *PRFTAU* - STORE PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C
C     PURPOSE.
C     --------
C          TO CALCULATE AND STORE THE PROFILE VARIABLES REQUIRED
C          IN SUBSEQUENT TRANSMITTANCE CALCULATIONS.
C
C**   INTERFACE.
C     ----------
C    *CALL* *    PRFTAU(KNPF,KLAPF,PSQWV,PSQQ,     *
C    *                  PXXM,PXXW,PXXO,PXXCW,KFLCW)*
C               *KNPF*  -  NUMBER OF PROFILES.
C               *KLAPF* -  LENGTH OF ATMOSPHERIC PROFILE VECTOR
C               *PSQWV*  - OUTPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *PSQQ*   - SAME AS PSQWV
C               *PXXM*   - OUTPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *PXXW*   - OUTPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *PXXO*   - OUTPUT FUNCS OF PROFILE FOR OZONE CALC.
C               *PXXCW*  - OUTPUT FUNCS OF PROFILE FOR LIQUID WATER CALC.
C               *KFLCW*  - INPUT FLAG FOR LIQUID WATER CALC.
C          TAKES INPUT FROM *COMMON*S * /PRFVAR/, /GEOPTH/ *.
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
C          CLW: RAY, APPL OPT, 11, 1836-1844, 1972.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        09/04/91.
C          L.PHALIPPOU    *ECMWF*        13/04/95.
C
C     MODIFICATIONS.
C     --------------
C          13/8/92.  FOR VERSION 2.  MOVE OUTPUTS TO ARGUMENTS.
C          05/7/93.  RTATOV.
C          13/04/95. SEC(THETA) IS REMOVED FROM THE PROGNOSTIC VARIABLES
C          21/02/96  CLOUD TOP and BOTTOM LOGIC IS SIMPLIFIED (L.P)
C          27/08/98  LOOP OPTIMISATION (E. GERARD)
C                    
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*        TO BE ADDED
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sircld.h"
#include "Sprfcon.h"
#include "Sprfref.h"
#include "Sprfvar.h"
#include "Sgeopth.h"
C
      REAL PSQWV(JPLEV,*),PSQQ(JPLEV,*),PXXM(JPCOFM,JPLEV,*),
     *PXXW(JPCOFW,JPLEV,*),PXXO(2,*),PXXCW(2,JPLEV,*)
      REAL ZVAP(JPPF),ZUMT(JPPF),ZUMTP(JPPF),ZUMW(JPPF),ZUMWP(JPPF)
      REAL ZDT(JPPF),ZDW(JPPF),ZDTDP(JPPF),ZDWDP(JPPF)
      DATA ZCW1/214309./,ZCWT/2066.4/   ! FROM RAY FORMULA
      DATA ZCW2/0.246/ ! =0.0241*100/G  ! FROM RAY FORMULA
C                         100/G CONVERTS (KG/KG)*HPA TO MM OF WATER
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
           PSQWV(1,JK)=SQRT(ZVAP(JK))
 210  CONTINUE
      DO 220 JK=1,KNPF
           DO 230 JL=2,NLEVW
                ZVAP(JK)=ZVAP(JK)+DPRES(JL)*0.5*
     *                                 (WMIX(JL,JK)+WMIX(JL-1,JK))
                PSQWV(JL,JK)=SQRT(ZVAP(JK))
 230       CONTINUE
           DO 235 JL=NLEVW+1,JPLEV
                ZVAP(JK)=DPRES(JL)*0.5*(WMIX(JL,JK)+WMIX(JL-1,JK))
                PSQWV(JL,JK)=SQRT(ZVAP(JK))
 235       CONTINUE
 220  CONTINUE
C
      DO 240 JK=1,KNPF
           ZUMT(JK)=0.
           ZUMTP(JK)=0.
           ZUMW(JK)=0.
           ZUMWP(JK)=0.
 240  CONTINUE
      DO 250 JK=1,KNPF
           DO 260 JL=1,JPLEV
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZDT(JK)=TEMP(JL,JK)-TREF(JL)
                IF (JL.GT.1) ZDT(JK)=0.5*(ZDT(JK)+
     *                                    TEMP(JL-1,JK)-TREF(JL-1))
                ZDW(JK)=WMIX(JL,JK)-WREF(JL)
                IF (JL.GT.1) ZDW(JK)=0.5*(ZDW(JK)+
     *                                    WMIX(JL-1,JK)-WREF(JL-1))
                ZDTDP(JK)=ZDT(JK)*DPRES(JL)
                ZUMT(JK)=ZUMT(JK)+ZDTDP(JK)
                ZUMTP(JK)=ZUMTP(JK)+ZDTDP(JK)*XPRES(JL)
                ZDWDP(JK)=ZDW(JK)*DPRES(JL)
                ZUMW(JK)=ZUMW(JK)+ZDWDP(JK)
                ZUMWP(JK)=ZUMWP(JK)+ZDWDP(JK)*XPRES(JL)
C
                PSQQ(JL,JK)=PSQWV(JL,JK)
C
C               VARIABLES FOR MIXED GAS TRANSMITTANCES
                PXXM(1,JL,JK)=ZDT(JK)
                PXXM(2,JL,JK)=ZDT(JK)*ZDT(JK)
                PXXM(3,JL,JK)=(ZUMT(JK)/XPRES(JL))
                PXXM(4,JL,JK)=(2.*ZUMTP(JK)/XPRES2(JL))
                PXXM(5,JL,JK)=0.
                PXXM(6,JL,JK)=0.
                PXXM(7,JL,JK)=0.
                PXXM(8,JL,JK)=0.
                PXXM(9,JL,JK)=0.
C               VARIABLES FOR WATER VAPOUR TRANSMITTANCE
                PXXW(1,JL,JK)=ZDT(JK)
                PXXW(2,JL,JK)=2.*ZUMTP(JK)/XPRES2(JL)
                PXXW(3,JL,JK)=ZDW(JK)
                PXXW(4,JL,JK)=2.*ZUMWP(JK)/XPRES2(JL)
                PXXW(5,JL,JK)=ZDT(JK)*PSQQ(JL,JK)
                PXXW(6,JL,JK)=ZDT(JK)*ZDT(JK)*PSQQ(JL,JK)
                PXXW(7,JL,JK)=ZDW(JK)*PSQQ(JL,JK)
                PXXW(8,JL,JK)=ZDW(JK)*ZDW(JK)*PSQQ(JL,JK)
                PXXW(9,JL,JK)=ZDW(JK)*ZDT(JK)*PSQQ(JL,JK)
 260       CONTINUE
 250  CONTINUE
C
C               VARIABLES FOR OZONE TRANSMITTANCE
      DO 270 JK=1,KNPF
           PXXO(2,JK)=(TOTO(JK)-257.)/223.
           PXXO(1,JK)=1.-PXXO(2,JK)
 270  CONTINUE
C
C               VARIABLES FOR LIQUID WATER TRANSMITTANCE
C     IF (KFLCW.EQ.1) THEN
      DO 280 JK=1,KNPF
           DO 290 JL=1,JPLEV
                ZCLW=0.
                IF (JL.GE.NLVCT(JK)) THEN
                  ZCLW=0.5*(CLW(JL,JK)+CLW(JL-1,JK))*DPRES(JL)
                ENDIF
                ZT=TEMP(JL,JK)
                IF (JL.NE.1) ZT=0.5*(ZT+TEMP(JL-1,JK))
                ZXXCW=ZCW1*EXP(-ZCWT/ZT)
                PXXCW(2,JL,JK)=ZCW2*ZXXCW*ZCLW
                PXXCW(1,JL,JK)=ZXXCW*ZXXCW
 290       CONTINUE
 280  CONTINUE
C     ENDIF
C
C     -----------------------------------------------------------------
C
      RETURN
      END
