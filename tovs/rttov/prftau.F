      SUBROUTINE PRFTAU(KNPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,
     & XPATH,XPATH1,SQTPTH,KSAT,
     * TEMP,WMIX,OZON)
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
C          *CALL* *PRFTAU(KNPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,KSAT)*
C               *KNPF*  -  NUMBER OF PROFILES.
C               *SQWVAP* - OUTPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQOZON* - OUTPUT SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C               *SQQ*    - OUTPUT SQRT(SEC(VIEW PATH AT SURFACE))*SQWVAP
C               *SQQA*   - OUTPUT SQWVAP*PATH
C               *SQQO*   - OUTPUT SQRT(SEC(VIEW PATH AT SURFACE))*SQOZON
C               *XXM*    - OUTPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - OUTPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - OUTPUT FUNCS OF PROFILE FOR OZONE CALC.
C               *KSAT*   - INPUT Satellite index
C          TAKES INPUT FROM *COMMON*S * /PRFVAR/, *.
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
C          7/1/97    FOR VERSION 3. MODIFY WATER VAPOUR PREDICTORS
C          2/7/97    FOR VERSION 4. INCLUDE OZONE IN FULL
C         20/6/97    FOR VERSION 4  Modify for full ozone 
C         9/7/98     FOR version 5
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*        TO BE ADDED
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfcon.h"
#include "prfref.h"
#include "xxtau.h"
#include "prflim.h"

      REAL XPATH(JPPF),XPATH1(JPPF),SQTPTH(JPPF)
      REAL TEMP(JPLEV,JPPF),WMIX(JPLEV,JPPF),OZON(JPLEV,JPPF)
C
      INTEGER, INTENT(IN) :: KNPF
      REAL ZVAP(KNPF),ZOZO(KNPF)
     S    ,ZUMT(0:NJPLEV,KNPF)
     S    ,ZUMTO(0:NJPLEV,KNPF)
     S    ,ZUMTP(0:NJPLEV,KNPF)
     S    ,ZUMTPO(0:NJPLEV,KNPF)
     S    ,ZUMWP(0:NJPLEV,KNPF)
     S    ,ZUODP(0:NJPLEV,KNPF)
     S    ,ZUMOP(0:NJPLEV,KNPF)
     S    ,ZIPRES(NJPLEV)
      REAL ZDT(NJPLEV,KNPF),ZDW(NJPLEV,KNPF)
      REAL ZDTO(NJPLEV,KNPF),ZDO(NJPLEV,KNPF)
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
           SQWVAP(1,JK)=SQRT(ZVAP(JK))
C               CALCULATE LAYER OZONE
           ZOZO(JK)=DPRES(1)*MAX(OZON(1,JK),OZMIN(1,KSAT))
           SQOZON(1,JK)=SQRT(ZOZO(JK))
 210  CONTINUE
      DO 230 JL=2,JPLEV
           DO 220 JK=1,KNPF
                IF (JL.LE.NLEVW) THEN
                     ZVAP(JK)=ZVAP(JK)+DPRES(JL)*0.5*
     *                                  (WMIX(JL,JK)+WMIX(JL-1,JK))
                ELSE
                     ZVAP(JK)=DPRES(JL)*0.5*(WMIX(JL,JK)+WMIX(JL-1,JK))
                ENDIF
                SQWVAP(JL,JK)=SQRT(ZVAP(JK))
                ZOZO(JK)=DPRES(JL)*0.5
     *                  *( MAX(OZON(JL  ,JK),OZMIN(JL  ,KSAT))
     *                    +MAX(OZON(JL-1,JK),OZMIN(JL-1,KSAT)))
                SQOZON(JL,JK)=SQRT(ZOZO(JK))
 220       CONTINUE
 230  CONTINUE
C
      DO 240 JK=1,KNPF
           ZUMT(0,JK)=0.
           ZUMTO(0,JK)=0.
           ZUMTP(0,JK)=0.
           ZUMTPO(0,JK)=0.
           ZUMWP(0,JK)=0.
           ZUMOP(0,JK)=0.
 240  CONTINUE
C
      JL=1
      DO JK=1,KNPF
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZDT(JL,JK)=TEMP(JL,JK)-TREF(JL,KSAT)
                ZDTO(JL,JK)=TEMP(JL,JK)-TOZREF(JL,KSAT)
                ZDW(JL,JK)=WMIX(JL,JK)-WREF(JL,KSAT)
                ZDO(JL,JK)=OZON(JL,JK)-OZREF(JL,KSAT)
                ZDTDP=ZDT(JL,JK)*DPRES(JL)
                ZDTDPO=ZDTO(JL,JK)*DPRES(JL)
                ZUMT(JL,JK)=ZUMT(JL-1,JK)+ZDTDP
                ZUMTO(JL,JK)=ZUMTO(JL-1,JK)+ZDTDPO
                ZUMTP(JL,JK)=ZUMTP(JL-1,JK)+ZDTDP*XPRES(JL)
                ZUMTPO(JL,JK)=ZUMTPO(JL-1,JK)+ZDTDPO*XPRES(JL)
                ZDWDP=ZDW(JL,JK)*DPRES(JL)
                ZDODP=ZDO(JL,JK)*DPRES(JL)
                ZUMWP(JL,JK)=ZUMWP(JL-1,JK)+ZDWDP*XPRES(JL)
                ZUMOP(JL,JK)=ZUMOP(JL-1,JK)+ZDODP*XPRES(JL)
      ENDDO
      DO 260 JL=2,JPLEV
           DO 250 JK=1,KNPF
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZDT(JL,JK)=TEMP(JL,JK)-TREF(JL,KSAT)
                ZDTO(JL,JK)=TEMP(JL,JK)-TOZREF(JL,KSAT)
                ZDT(JL,JK)=0.5*(ZDT(JL,JK)+
     *                                    TEMP(JL-1,JK)-TREF(JL-1,KSAT))
                 ZDTO(JL,JK)=0.5*(ZDTO(JL,JK)+
     *                                  TEMP(JL-1,JK)-TOZREF(JL-1,KSAT))
                ZDW(JL,JK)=WMIX(JL,JK)-WREF(JL,KSAT)
                ZDO(JL,JK)=OZON(JL,JK)-OZREF(JL,KSAT)
                ZDW(JL,JK)=0.5*(ZDW(JL,JK)+
     *                                    WMIX(JL-1,JK)-WREF(JL-1,KSAT))
                ZDO(JL,JK)=0.5*(ZDO(JL,JK)+
     *                                   OZON(JL-1,JK)-OZREF(JL-1,KSAT))
                ZDTDP=ZDT(JL,JK)*DPRES(JL)
                ZDTDPO=ZDTO(JL,JK)*DPRES(JL)
                ZUMT(JL,JK)=ZUMT(JL-1,JK)+ZDTDP
                ZUMTO(JL,JK)=ZUMTO(JL-1,JK)+ZDTDPO
                ZUMTP(JL,JK)=ZUMTP(JL-1,JK)+ZDTDP*XPRES(JL)
                ZUMTPO(JL,JK)=ZUMTPO(JL-1,JK)+ZDTDPO*XPRES(JL)
                ZDWDP=ZDW(JL,JK)*DPRES(JL)
                ZDODP=ZDO(JL,JK)*DPRES(JL)
                ZUMWP(JL,JK)=ZUMWP(JL-1,JK)+ZDWDP*XPRES(JL)
                ZUMOP(JL,JK)=ZUMOP(JL-1,JK)+ZDODP*XPRES(JL)
  250      CONTINUE
  260 CONTINUE
C
C-- This following line is necessary for reproducible results on Fujitsu!
      ZIPRES(:)=1./XPRES(:)
      DO 280 JK=1,KNPF
           DO 270 JL=1,JPLEV
                SQQ(JL,JK)=SQWVAP(JL,JK)*SQTPTH(JK)
                SQQA(JL,JK)=SQWVAP(JL,JK)*XPATH(JK)
                SQQO(JL,JK)=SQOZON(JL,JK)*SQTPTH(JK)
C
C ------------- VARIABLES FOR MIXED GAS TRANSMITTANCES
                XXM(JL,JK,1)=ZDT(JL,JK)*XPATH(JK)
                XXM(JL,JK,2)=ZDT(JL,JK)*ZDT(JL,JK)*XPATH(JK)
                XXM(JL,JK,3)=ZUMT(JL,JK)*ZIPRES(JL)*XPATH(JK)
                XXM(JL,JK,4)=(2.*ZUMTP(JL,JK)/XPRES2(JL))*XPATH(JK)
                XXM(JL,JK,5)=XPATH1(JK)
                XXM(JL,JK,6)=XPATH1(JK)*XPATH1(JK)
                XXM(JL,JK,7)=ZUMT(JL,JK)*ZIPRES(JL)*XPATH1(JK)
                XXM(JL,JK,8)=(2.*ZUMTP(JL,JK)/XPRES2(JL))*XPATH1(JK)
                XXM(JL,JK,9)=ZDT(JL,JK)*XPATH1(JK)
C
C ------------  VARIABLES FOR WATER VAPOUR TRANSMITTANCE
                XXW(JL,JK,1)=ZDT(JL,JK)
                XXW(JL,JK,2)=2.*ZUMTP(JL,JK)/XPRES2(JL)
                XXW(JL,JK,3)=ZDW(JL,JK)
                XXW(JL,JK,4)=2.*ZUMWP(JL,JK)/XPRES2(JL)
                XXW(JL,JK,5)=ZDT(JL,JK)*SQQ(JL,JK)
                XXW(JL,JK,6)=ZDT(JL,JK)*ZDT(JL,JK)*SQQ(JL,JK)
                XXW(JL,JK,7)=ZDW(JL,JK)*SQQ(JL,JK)
                IF(NRTTOV.LE.2)THEN      ! old predictors
                 XXW(JL,JK,8)=ZDW(JL,JK)*ZDW(JL,JK)*SQQ(JL,JK)
                 XXW(JL,JK,9)=ZDW(JL,JK)*ZDT(JL,JK)*SQQ(JL,JK)
                ELSE                     ! new predictors
                 XXW(JL,JK,8)=SQQ(JL,JK)*XPATH1(JK)   
                 XXW(JL,JK,9)=SQQ(JL,JK)*XPATH1(JK)*XPATH1(JK)
                ENDIF
C
C ------------- VARIABLES FOR OZONE TRANSMITTANCE
                XXO(JL,JK,1)=ZDTO(JL,JK)
                XXO(JL,JK,2)=2.*ZUMTPO(JL,JK)/XPRES2(JL)
                XXO(JL,JK,3)=ZDO(JL,JK)
                XXO(JL,JK,4)=2.*ZUMOP(JL,JK)/XPRES2(JL)
                XXO(JL,JK,5)=ZDTO(JL,JK)*SQQO(JL,JK)
                XXO(JL,JK,6)=ZDTO(JL,JK)*ZDTO(JL,JK)*SQQO(JL,JK)
                XXO(JL,JK,7)=ZDO(JL,JK)*SQQO(JL,JK)
                XXO(JL,JK,8)=SQQO(JL,JK)*XPATH1(JK)   
                XXO(JL,JK,9)=SQQO(JL,JK)*XPATH1(JK)*XPATH1(JK)
 270       CONTINUE
 280  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END







