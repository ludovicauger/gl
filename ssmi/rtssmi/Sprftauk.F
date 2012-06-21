      SUBROUTINE SPRFTAUK(KNPF,KPROF,JPCHAN,PSQWV,PSQQ,
     *                  PXXM,PXXW,PXXO,PXXCW,
     *                  PSQWV5,PSQQ5,PXXM5,PXXW5,PXXO5,PXXCW5,KFLCW5)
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
C    *CALL*    * PRFTAUK(KNPF,KLAPF,PSQWV,PSQQ,                      *
C    *                  PXXM,PXXW,PXXO,PXXCW,                         *
C    *                  PSQWV5,PSQQ5,PXXM5,PXXW5,PXXO5,PXXCW5,KFLCW5) *
C               *KNPF*  -  NUMBER OF PROFILES.
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *PSQWV*  - INPUT K OF SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *PSQQ*   - SAME AS PSQWV
C               *PXXM*   - INPUT K OF FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *PXXW*   - INPUT K OF FUNCS OF PROFILE FOR WATER VAP CALC.
C               *PXXO*   - INPUT K OF FUNCS OF PROFILE FOR OZONE CALC.
C               *PXXCW*  - INPUT K OF FUNCS OF PROFILE FOR LIQUID WATER CALC.
C               *PSQWV5* - INPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *PSQQ5*  - INPUT SQRT(SEC(VIEW PATH AT SURF)*PSQWV5
C               *PXXM5*  - INPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *PXXW5*  - INPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *PXXO5*  - INPUT FUNCS OF PROFILE FOR OZONE CALC.
C               *PXXCW5  - INPUT FUNCS OF PROFILE FOR LIQUID WATER CALC.
C               *KFLCW5* - INPUT FLAG FOR LIQUID WATER CALC.
C          PUTS OUTPUT IN *COMMON/SPRFVARK/ *.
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
C          CLW: RAY, APPL OPT, 11, 1836-1844, 1972.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        09/04/91.
C
C     MODIFICATIONS.
C     --------------
C          13/8/92.  FOR VERSION 2.  MOVE INPUTS TO ARGUMENTS.
C          22/7/93.  RTATOV.
C          13/04/95. SEC(THETA) IS REMOVED FROM THE PROGNOSTIC VARIABLES
C          21/02/96  CLOUD TOP and BOTTOM LOGIC IS SIMPLIFIED (L.P)
C          27/08/98  LOOP OPTIMISATION (E. GERARD)
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*        TO BE ADDED
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sircldk.h"
#include "Sprfcon.h"
#include "Sprfref.h"
#include "Sprfvark.h"
#include "Sgeopth.h"
C
      REAL PSQWV(JPLEV,*),PSQQ(JPLEV,*),PXXM(JPCOFM,JPLEV,*),
     *PXXW(JPCOFW,JPLEV,*),PXXO(2,*),PXXCW(2,JPLEV,*)
      REAL PSQWV5(JPLEV,*),PSQQ5(JPLEV,*),PXXM5(JPCOFM,JPLEV,*),
     *PXXW5(JPCOFW,JPLEV,*),PXXO5(2,*),PXXCW5(2,JPLEV,*)
      INTEGER KPROF(*)
      REAL ZLOC(JPLEV,JPCHPF),ZDT(JPLEV,JPCHPF),ZDW(JPLEV,JPCHPF)
      REAL ZVAP(JPCHPF),ZUMT(JPCHPF),ZUMTP(JPCHPF)
      REAL ZUMW(JPCHPF),ZUMWP(JPCHPF)
      REAL ZDTDP(JPCHPF),ZDWDP(JPCHPF)
      DATA ZCW1/214309./,ZCWT/2066.4/   ! FROM RAY FORMULA
      DATA ZCW2/0.246/ ! =0.0241*100/G  ! FROM RAY FORMULA
C                         100/G CONVERTS (KG/KG)*HPA TO MM OF WATER
C
C     -----------------------------------------------------------------
C*         2.   CALCULATE VARIABLES FOR TRANSMITTANCE CALCULATION.
C               --------- --------- --- ------------- -----------
 200  CONTINUE
C               FOR EACH PROFILE
C
C               VARIABLES FOR LIQUID WATER TRANSMITTANCE
C     IF (KFLCW5.EQ.1) THEN
      DO 280 JK=1,NCHAN
           JPK=KPROF(JK)
           DO 290 JL=JPLEV,1,-1
                ZT5=TEMP5(JL,JPK)
                IF (JL.NE.1) ZT5=0.5*(ZT5+TEMP5(JL-1,JPK))
                ZXXCW5=ZCW1*EXP(-ZCWT/ZT5)
                ZXXCW=2.*ZXXCW5*PXXCW(1,JL,JK)
                PXXCW(1,JL,JK)=0.
                ZCLW=ZCW2*ZXXCW5*PXXCW(2,JL,JK)
                ZXXCW=ZXXCW +
     *               (PXXCW5(2,JL,JPK)/ZXXCW5)*PXXCW(2,JL,JK)
                PXXCW(2,JL,JK)=0.
                ZT=ZXXCW5*(ZCWT/(ZT5*ZT5))*ZXXCW
                IF (JL.NE.1) THEN
                      TEMP(JL-1,JK)=TEMP(JL-1,JK)+0.5*ZT
                      ZT=0.5*ZT
                ENDIF
                TEMP(JL,JK)=TEMP(JL,JK)+ZT
                ZLOC(JL,JK)=0.5*DPRES(JL)*ZCLW
 290       CONTINUE
           DO 291 JL=JPLEV,NLVCT5(JPK),-1
                  CLW(JL,JK)=CLW(JL,JK)+ZLOC(JL,JK)
                  CLW(JL-1,JK)=CLW(JL-1,JK)+ZLOC(JL,JK)
 291       CONTINUE
 280  CONTINUE
C     ENDIF
C
C               VARIABLES FOR OZONE TRANSMITTANCE
      DO 270 JK=1,NCHAN
           PXXO(2,JK)=PXXO(2,JK)-PXXO(1,JK)                !
           PXXO(1,JK)=0.
           TOTO(JK)=TOTO(JK)+PXXO(2,JK)/223.                      !
           PXXO(2,JK)=0.
 270  CONTINUE
C
      DO 240 JK=1,NCHAN
           ZUMT(JK)=0.
           ZUMTP(JK)=0.
           ZUMW(JK)=0.
           ZUMWP(JK)=0.
 240  CONTINUE
      DO 250 JK=1,NCHAN
           JPK=KPROF(JK)
           DO 260 JL=JPLEV,1,-1
                ZDT(JL,JK)=0.
                ZDW(JL,JK)=0.
                ZDTDP(JK)=0.
                ZDWDP(JK)=0.
C               VARIABLES FOR WATER VAPOUR TRANSMITTANCE
                ZA=PXXW5(1,JL,JPK)*PXXW5(3,JL,JPK)
                ZB=PXXW5(1,JL,JPK)*PSQQ5(JL,JPK)
                ZC=PXXW5(3,JL,JPK)*PSQQ5(JL,JPK)
                PSQQ(JL,JK)=PSQQ(JL,JK)+ZA*PXXW(9,JL,JK)
                ZDT(JL,JK)=ZDT(JL,JK)+ZC*PXXW(9,JL,JK)
                ZDW(JL,JK)=ZDW(JL,JK)+ZB*PXXW(9,JL,JK)
                PXXW(9,JL,JK)=0.
                ZDW(JL,JK)=ZDW(JL,JK)+2.*ZC*PXXW(8,JL,JK)
                PSQQ(JL,JK)=PSQQ(JL,JK)+PXXW5(3,JL,JPK)**2*PXXW(8,JL,JK)
                PXXW(8,JL,JK)=0.
                PSQQ(JL,JK)=PSQQ(JL,JK)+PXXW5(3,JL,JPK)*PXXW(7,JL,JK)
                ZDW(JL,JK)=ZDW(JL,JK)+PSQQ5(JL,JPK)*PXXW(7,JL,JK)
                PXXW(7,JL,JK)=0.
                ZDT(JL,JK)=ZDT(JL,JK)+2.*ZB*PXXW(6,JL,JK)
                PSQQ(JL,JK)=PSQQ(JL,JK)+PXXW5(1,JL,JPK)**2*PXXW(6,JL,JK)
                PXXW(6,JL,JK)=0.
                PSQQ(JL,JK)=PSQQ(JL,JK)+PXXW5(1,JL,JPK)*PXXW(5,JL,JK)
                ZDT(JL,JK)=ZDT(JL,JK)+PSQQ5(JL,JPK)*PXXW(5,JL,JK)
                PXXW(5,JL,JK)=0.
                ZDW(JL,JK)=ZDW(JL,JK)+PXXW(3,JL,JK)
                PXXW(3,JL,JK)=0.
                ZDT(JL,JK)=ZDT(JL,JK)+PXXW(1,JL,JK)
                PXXW(1,JL,JK)=0.

C
C               VARIABLES FOR MIXED GAS TRANSMITTANCES
                ZD=0.
                PXXM(9,JL,JK)=0.
                PXXM(8,JL,JK)=0.
                PXXM(7,JL,JK)=0.
                PXXM(6,JL,JK)=0.
                PXXM(5,JL,JK)=0.
                ZDT(JL,JK)=ZDT(JL,JK)+2.*PXXM5(1,JL,JPK)*PXXM(2,JL,JK)
                PXXM(2,JL,JK)=0.
                ZDT(JL,JK)=ZDT(JL,JK)+PXXM(1,JL,JK)
                PXXM(1,JL,JK)=0.
C
                PSQWV(JL,JK)=PSQWV(JL,JK)+PSQQ(JL,JK)
                PSQQ(JL,JK)=0.
 260       CONTINUE
           DO 261 JL=JPLEV,1,-1
C
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZUMWP(JK)=ZUMWP(JK)+(2./XPRES2(JL))*PXXW(4,JL,JK)
                PXXW(4,JL,JK)=0.
                ZUMTP(JK)=ZUMTP(JK)+(2./XPRES2(JL))*PXXW(2,JL,JK)
                PXXW(2,JL,JK)=0.
                ZUMTP(JK)=ZUMTP(JK)+(2./XPRES2(JL))*PXXM(4,JL,JK)
                PXXM(4,JL,JK)=0.
                ZUMT(JK)=ZUMT(JK)+PXXM(3,JL,JK)/XPRES(JL)
                PXXM(3,JL,JK)=0.
                ZDWDP(JK)=XPRES(JL)*ZUMWP(JK)
                ZDWDP(JK)=ZDWDP(JK)+ZUMW(JK)
                ZDW(JL,JK)=ZDW(JL,JK)+DPRES(JL)*ZDWDP(JK)
                ZDTDP(JK)=XPRES(JL)*ZUMTP(JK)
                ZDTDP(JK)=ZDTDP(JK)+ZUMT(JK)
                ZDT(JL,JK)=ZDT(JL,JK)+DPRES(JL)*ZDTDP(JK)
 261       CONTINUE
           DO JL=JPLEV,2,-1
                WMIX(JL,JK)=WMIX(JL,JK)+0.5*ZDW(JL,JK)
                WMIX(JL-1,JK)=WMIX(JL-1,JK)+0.5*ZDW(JL,JK)
                TEMP(JL,JK)=TEMP(JL,JK)+0.5*ZDT(JL,JK)
                TEMP(JL-1,JK)=TEMP(JL-1,JK)+0.5*ZDT(JL,JK)
           ENDDO
           WMIX(1,JK)=WMIX(1,JK)+ZDW(1,JK)
           TEMP(1,JK)=TEMP(1,JK)+ZDT(1,JK)
 250  CONTINUE
C
C               CALCULATE LAYER WATER VAPOUR
      DO 220 JK=1,NCHAN
           JPK=KPROF(JK)
           DO 230 JL=JPLEV,NLEVW+1,-1
                ZVAP(JK)=(0.5/PSQWV5(JL,JPK))*PSQWV(JL,JK)
                WMIX(JL,JK)=WMIX(JL,JK)+0.5*DPRES(JL)*ZVAP(JK)
                WMIX(JL-1,JK)=WMIX(JL-1,JK)+0.5*DPRES(JL)*ZVAP(JK)
                PSQWV(JL,JK)=0.
 230       CONTINUE
           ZVAP(JK)=0.
           DO 231 JL=NLEVW,1,-1
                ZVAP(JK)=ZVAP(JK)+(0.5/PSQWV5(JL,JPK))*PSQWV(JL,JK)
                WMIX(JL,JK)=WMIX(JL,JK)+0.5*DPRES(JL)*ZVAP(JK)
                IF (JL.NE.1) THEN
                   WMIX(JL-1,JK)=WMIX(JL-1,JK)+0.5*DPRES(JL)*ZVAP(JK)
                ENDIF
                PSQWV(JL,JK)=0.
 231       CONTINUE 
           
 220  CONTINUE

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

