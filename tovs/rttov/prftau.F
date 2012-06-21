      SUBROUTINE PRFTAU(KNPF,SQWVAP,SQQ,XXM,XXW,XXO,KSAT)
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
C          *CALL* *PRFTAU(KNPF,SQWVAP,SQQ,XXM,XXW,XXO)*
C               *KNPF*  -  NUMBER OF PROFILES.
C               *SQWVAP* - OUTPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ*    - OUTPUT SQRT(SEC(VIEW PATH AT SURFACE))*SQWVAP
C               *XXM*    - OUTPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - OUTPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - OUTPUT FUNCS OF PROFILE FOR OZONE CALC.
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
#include "prfvar.h"
#include "geopth.h"
#include "xxtau.h"
C
      REAL ZVAP(JPPF)
     S    ,ZUMT(0:JPLEV,JPPF)
     S    ,ZUMTP(0:JPLEV,JPPF)
     S    ,ZUMWP(0:JPLEV,JPPF)
     S    ,ZIPRES(JPLEV)
      REAL ZDT(JPLEV,JPPF),ZDW(JPLEV,JPPF)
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
 220       CONTINUE
 230  CONTINUE
C
      DO 240 JK=1,KNPF
           ZUMT(0,JK)=0.
           ZUMTP(0,JK)=0.
           ZUMWP(0,JK)=0.
 240  CONTINUE
      DO JL=1,JPLEV
           DO JK=1,KNPF
C               CALCULATE DEVIATIONS FROM REFERENCE PROFILE
                ZDT(JL,JK)=TEMP(JL,JK)-TREF(JL,KSAT)
                IF (JL.GT.1) ZDT(JL,JK)=0.5*(ZDT(JL,JK)+
     *                                    TEMP(JL-1,JK)-TREF(JL-1,KSAT))
                ZDW(JL,JK)=WMIX(JL,JK)-WREF(JL,KSAT)
                IF (JL.GT.1) ZDW(JL,JK)=0.5*(ZDW(JL,JK)+
     *                                    WMIX(JL-1,JK)-WREF(JL-1,KSAT))
                ZDTDP=ZDT(JL,JK)*DPRES(JL)
                ZUMT(JL,JK)=ZUMT(JL-1,JK)+ZDTDP
                ZUMTP(JL,JK)=ZUMTP(JL-1,JK)+ZDTDP*XPRES(JL)
                ZDWDP=ZDW(JL,JK)*DPRES(JL)
                ZUMWP(JL,JK)=ZUMWP(JL-1,JK)+ZDWDP*XPRES(JL)
           ENDDO
      ENDDO
C
C-- This following line is necessary for reproducible results on Fujitsu!
      ZIPRES(:)=1./XPRES(:)
      DO JK=1,KNPF
           DO JL=1,JPLEV
                SQQ(JL,JK)=SQWVAP(JL,JK)*SQTPTH(JK)
C
C               VARIABLES FOR MIXED GAS TRANSMITTANCES
                XXM(1,JL,JK)=ZDT(JL,JK)*XPATH(JK)
                XXM(2,JL,JK)=ZDT(JL,JK)*ZDT(JL,JK)*XPATH(JK)
                XXM(3,JL,JK)=ZUMT(JL,JK)*ZIPRES(JL)*XPATH(JK)
                XXM(4,JL,JK)=(2.*ZUMTP(JL,JK)/XPRES2(JL))*XPATH(JK)
                XXM(5,JL,JK)=XPATH1(JK)
                XXM(6,JL,JK)=XPATH1(JK)*XPATH1(JK)
                XXM(7,JL,JK)=ZUMT(JL,JK)*ZIPRES(JL)*XPATH1(JK)
                XXM(8,JL,JK)=(2.*ZUMTP(JL,JK)/XPRES2(JL))*XPATH1(JK)
                XXM(9,JL,JK)=ZDT(JL,JK)*XPATH1(JK)
C
C               VARIABLES FOR WATER VAPOUR TRANSMITTANCE
                XXW(1,JL,JK)=ZDT(JL,JK)
                XXW(2,JL,JK)=2.*ZUMTP(JL,JK)/XPRES2(JL)
                XXW(3,JL,JK)=ZDW(JL,JK)
                XXW(4,JL,JK)=2.*ZUMWP(JL,JK)/XPRES2(JL)
                XXW(5,JL,JK)=ZDT(JL,JK)*SQQ(JL,JK)
                XXW(6,JL,JK)=ZDT(JL,JK)*ZDT(JL,JK)*SQQ(JL,JK)
                XXW(7,JL,JK)=ZDW(JL,JK)*SQQ(JL,JK)
                XXW(8,JL,JK)=ZDW(JL,JK)*ZDW(JL,JK)*SQQ(JL,JK)
                XXW(9,JL,JK)=ZDW(JL,JK)*ZDT(JL,JK)*SQQ(JL,JK)
           ENDDO
      ENDDO
C
C               VARIABLES FOR OZONE TRANSMITTANCE
      DO 270 JK=1,KNPF
           XXO(2,JK)=(TOTO(JK)-257.)/223.
           XXO(1,JK)=1.-XXO(2,JK)
 270  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END
