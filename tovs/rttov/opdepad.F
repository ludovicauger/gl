      SUBROUTINE OPDEPAD(KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,XXM,XXW,XXO,
     *                   OPDP5,OPDPREF5,SQQ5,XXM5,XXW5,XXO5)
C
C**** *OPDEPAD* - AD OF CALCULATION OF OPTICAL DEPTHS.
C
C     PURPOSE.
C     --------
C          AD OF ROUTINE
C          TO CALCULATE OPTICAL DEPTHS FOR A NUMBER OF CHANNELS
C          AND PROFILES FROM EVERY PRESSURE LEVEL TO SPACE.
C
C**   INTERFACE.
C     ----------
C          *CALL* *OPDEPAD(KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,XXM,XXW,XXO,*
C                       *OPDP5,SQQ5,XXM5,XXW5,XXO5)*
C               *KCHAN* - INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* - INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*  - INPUT SATELLITE INDEX.
C               *OPDP*  - INPUT AD OF OPTICAL DEPTHS.
C               *SQQ*   - OUTPUT AD OF SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *XXM*   - OUTPUT AD OF FUNCTIONS OF PROFILE FOR MIXED GAS CALC
C               *XXW*   - OUTPUT AD OF FUNCTIONS OF PROFILE FOR WATER VAP CALC
C               *XXO*   - OUTPUT AD OF FUNCTIONS OF PROFILE FOR OZONE CALC
C               *OPDP5* - INPUT OPTICAL DEPTHS.
C               *SQQ5*  - INPUT SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *XXM5*  - INPUT FUNCTIONS OF PROFILE FOR MIXED GAS CALC
C               *XXW5*  - INPUT FUNCTIONS OF PROFILE FOR WATER VAP CALC
C               *XXO5*  - INPUT FUNCTIONS OF PROFILE FOR OZONE CALC
C
C     METHOD.
C     -------
C          FOR GASES:
C          SEE REFERENCE.
C          FOR CLOUD LIQUID WATER:
C          NOT YET CODED.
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
C          J.R.EYRE       *ECMWF*        6/12/90.
C
C     MODIFICATIONS.
C     --------------
C          04/03/92. CHANGE TO +VE OPT DEPTH AND ADD TRAPS
C          04/09/92. VERSION 2 CHANGES.  MOVE IO TO ARGUMENTS, ADD SAT INDEX,
C          15/08/97  CORRECT BUG IN CHECK OF +VE OPT DEP, K, TL, AD (ERIK)
C                    REVERSE LOOP ORDERS (FASTER).
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "tovchn.h"
#include "geopth.h"
#include "optdeptl.h"
#include "prfcon.h"
#include "taucfn.h"
#include "xxtautl.h"
C
      REAL ZWK(NJPCHPF,NJPLEV),ZSQQ(NJPCHPF)
      INTEGER KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         3.   LIQUID WATER (MICROWAVE CHANNELS).
C               ------ ----- ---------- ---------
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
C*         2.   APPLY GAMMA CORRECTIONS AND CHANGE TO +VE OPT DEPTH.
C               ----- ----- ----------- --- ------ -- --- --- ------
 200  CONTINUE
C                    CHECK FOR REASONABLE VALUE
      DO 240 JL=NJPLEV,1,-1
           DO 230 J=1,KNCHPF
                IF (JL.EQ.1) THEN
                     IF (OPDPREF5(J,JL).LT.0.) OPDP(J,JL)=0.
                ELSE
                     IF (OPDPREF5(J,JL).LT.OPDP5(J,JL)) THEN
                           OPDP(J,JL-1)=OPDP(J,JL-1)+OPDP(J,JL)
                           OPDP(J,JL)=0.
                     ENDIF
                ENDIF
 230       CONTINUE
 240  CONTINUE
      OPDP5(:,:)=OPDPREF5(:,:)
      DO 220 J=1,KNCHPF
           ICH=KCHAN(J)
           DO 210 JL=1,NJPLEV
                OPDP(J,JL)=-OPDP(J,JL)*GAMMA(ICH,KSAT)
 210       CONTINUE
 220  CONTINUE
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ------- ------- ------ -------
 100  CONTINUE
C
C*         1.3  OZONE
C
      DO 136 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 134 JL=1,NJPLEV
                XXO(1,IPF)=XXO(1,IPF)+
     *       (1.+XPATH1(IPF)*CFO(3,JL,ICH,KSAT))*
     *       CFO(1,JL,ICH,KSAT)*OPDP(J,JL)
                XXO(2,IPF)=XXO(2,IPF)+
     *       (1.+XPATH1(IPF)*CFO(4,JL,ICH,KSAT))*
     *       CFO(2,JL,ICH,KSAT)*OPDP(J,JL)
 134       CONTINUE
 136  CONTINUE
C
C*         1.2  WATER VAPOUR
C
      DO 121 J=1,KNCHPF
           OPDPA(J)=0.
 121  CONTINUE
      DO 123 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 122 JL=NJPLEV,NLEVW,-1         !    NOTE START LEVEL
                ZWK(J,JL)=
     *               CFW(1,JL,ICH,KSAT)*XXW5(1,JL,IPF)+
     *               CFW(2,JL,ICH,KSAT)*XXW5(2,JL,IPF)+
     *               CFW(3,JL,ICH,KSAT)*XXW5(3,JL,IPF)+
     *               CFW(4,JL,ICH,KSAT)*XXW5(4,JL,IPF)+
     *               CFW(5,JL,ICH,KSAT)*XXW5(5,JL,IPF)+
     *               CFW(6,JL,ICH,KSAT)*XXW5(6,JL,IPF)+
     *               CFW(7,JL,ICH,KSAT)*XXW5(7,JL,IPF)+
     *               CFW(8,JL,ICH,KSAT)*XXW5(8,JL,IPF)+
     *               CFW(9,JL,ICH,KSAT)*XXW5(9,JL,IPF)+
     *               CFW(10,JL,ICH,KSAT)
 122       CONTINUE
 123  CONTINUE
      DO 126 JL=NJPLEV,NLEVW,-1         !    NOTE START LEVEL
           DO 124 J=1,KNCHPF
                IPF=KPROF(J)
                OPDPA(J)=OPDPA(J)+OPDP(J,JL)
                ZSQQ(J)=OPDPA(J)*ZWK(J,JL)
                ZWK(J,JL)=SQQ5(JL,IPF)*OPDPA(J)
 124       CONTINUE
           DO 125 J=1,KNCHPF
                IPF=KPROF(J)
                SQQ(JL,IPF)=SQQ(JL,IPF) + ZSQQ(J)
 125       CONTINUE
 126  CONTINUE
      DO 128 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 127 JL=NJPLEV,NLEVW,-1   ! NOTE START LEVEL
                XXW(1,JL,IPF)=XXW(1,JL,IPF)+CFW(1,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(2,JL,IPF)=XXW(2,JL,IPF)+CFW(2,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(3,JL,IPF)=XXW(3,JL,IPF)+CFW(3,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(4,JL,IPF)=XXW(4,JL,IPF)+CFW(4,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(5,JL,IPF)=XXW(5,JL,IPF)+CFW(5,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(6,JL,IPF)=XXW(6,JL,IPF)+CFW(6,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(7,JL,IPF)=XXW(7,JL,IPF)+CFW(7,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(8,JL,IPF)=XXW(8,JL,IPF)+CFW(8,JL,ICH,KSAT)*ZWK(J,JL)
                XXW(9,JL,IPF)=XXW(9,JL,IPF)+CFW(9,JL,ICH,KSAT)*ZWK(J,JL)
 127       CONTINUE
 128  CONTINUE
C
C*         1.1  UNIFORMLY MIXED GASES
C
      DO 111 J=1,KNCHPF
           OPDPA(J)=0.
 111  CONTINUE
      DO 113 JL=NJPLEV,1,-1
           DO 112 J=1,KNCHPF
                OPDPA(J)=OPDPA(J)+OPDP(J,JL)
                ZWK(J,JL)=OPDPA(J)
 112       CONTINUE
 113  CONTINUE
      DO 116 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 114 JL=NJPLEV,1,-1
                XXM(1,JL,IPF)=XXM(1,JL,IPF)+CFM(1,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(2,JL,IPF)=XXM(2,JL,IPF)+CFM(2,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(3,JL,IPF)=XXM(3,JL,IPF)+CFM(3,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(4,JL,IPF)=XXM(4,JL,IPF)+CFM(4,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(5,JL,IPF)=XXM(5,JL,IPF)+CFM(5,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(6,JL,IPF)=XXM(6,JL,IPF)+CFM(6,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(7,JL,IPF)=XXM(7,JL,IPF)+CFM(7,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(8,JL,IPF)=XXM(8,JL,IPF)+CFM(8,JL,ICH,KSAT)*ZWK(J,JL)
                XXM(9,JL,IPF)=XXM(9,JL,IPF)+CFM(9,JL,ICH,KSAT)*ZWK(J,JL)
 114       CONTINUE
 116  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



