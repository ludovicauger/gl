      SUBROUTINE OPDEPTL(KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,XXM,XXW,XXO,
     *                   OPDP5,OPDPREF5,SQQ5,XXM5,XXW5,XXO5)
C
C**** *OPDEPTL* - TL OF CALCULATION OF OPTICAL DEPTHS.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE
C          TO CALCULATE OPTICAL DEPTHS FOR A NUMBER OF CHANNELS
C          AND PROFILES FROM EVERY PRESSURE LEVEL TO SPACE.
C
C**   INTERFACE.
C     ----------
C          *CALL* *OPDEPTL(KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,XXM,XXW,XXO,*
C                       *OPDP5,SQQ5,XXM5,XXW5,XXO5)*
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*  - INPUT SATELLITE INDEX.
C               *OPDP*  - OUTPUT TL OF OPTICAL DEPTHS.
C               *SQQ*   - INPUT TL OF SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *XXM*   - INPUT TL OF FUNCTIONS OF PROFILE FOR MIXED GAS CALC
C               *XXW*   - INPUT TL OF FUNCTIONS OF PROFILE FOR WATER VAP CALC
C               *XXO*   - INPUT TL OF FUNCTIONS OF PROFILE FOR OZONE CALC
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
C          04/03/92. JRE. CHANGE TO +VE OPT DEPTH AND ADD TRAPS
C          04/09/92. FOR VERSION 2. MOVE IO TO ARGUMENTS, ADD SAT INDEX,
C          15/08/97  CORRECT BUG IN CHECK OF +VE OPT DEP, K, TL, AD (ERIK)
C                    CHANGE INNER LOOPS (FASTER).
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
      REAL ZOPDP(NJPCHPF,NJPLEV)
      INTEGER KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ------- ------- ------ -------
 100  CONTINUE
C
C*         1.1  UNIFORMLY MIXED GASES
C
      DO 111 J=1,KNCHPF
           OPDPA(J)=0.
 111  CONTINUE
      DO 113 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 112 JL=1,NJPLEV
                ZOPDP(J,JL)=
     *               CFM(1,JL,ICH,KSAT)*XXM(1,JL,IPF)+
     *               CFM(2,JL,ICH,KSAT)*XXM(2,JL,IPF)+
     *               CFM(3,JL,ICH,KSAT)*XXM(3,JL,IPF)+
     *               CFM(4,JL,ICH,KSAT)*XXM(4,JL,IPF)+
     *               CFM(5,JL,ICH,KSAT)*XXM(5,JL,IPF)+
     *               CFM(6,JL,ICH,KSAT)*XXM(6,JL,IPF)+
     *               CFM(7,JL,ICH,KSAT)*XXM(7,JL,IPF)+
     *               CFM(8,JL,ICH,KSAT)*XXM(8,JL,IPF)+
     *               CFM(9,JL,ICH,KSAT)*XXM(9,JL,IPF)
 112       CONTINUE
 113  CONTINUE
      DO 116 JL=1,NJPLEV
           DO 114 J=1,KNCHPF
                OPDPA(J)=OPDPA(J)+ZOPDP(J,JL)
                OPDP(J,JL)=OPDPA(J)
 114       CONTINUE
 116  CONTINUE
C
C*         1.2  WATER VAPOUR
C
      DO 121 J=1,KNCHPF
           OPDPA(J)=0.
 121  CONTINUE
      DO 123 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 122 JL=NLEVW,NJPLEV         !    NOTE START LEVEL
                ZOPDP(J,JL)=SQQ(JL,IPF)*(
     *               CFW(1,JL,ICH,KSAT)*XXW5(1,JL,IPF)+
     *               CFW(2,JL,ICH,KSAT)*XXW5(2,JL,IPF)+
     *               CFW(3,JL,ICH,KSAT)*XXW5(3,JL,IPF)+
     *               CFW(4,JL,ICH,KSAT)*XXW5(4,JL,IPF)+
     *               CFW(5,JL,ICH,KSAT)*XXW5(5,JL,IPF)+
     *               CFW(6,JL,ICH,KSAT)*XXW5(6,JL,IPF)+
     *               CFW(7,JL,ICH,KSAT)*XXW5(7,JL,IPF)+
     *               CFW(8,JL,ICH,KSAT)*XXW5(8,JL,IPF)+
     *               CFW(9,JL,ICH,KSAT)*XXW5(9,JL,IPF)+
     *               CFW(10,JL,ICH,KSAT)) + SQQ5(JL,IPF)*(
     *               CFW(1,JL,ICH,KSAT)*XXW(1,JL,IPF)+
     *               CFW(2,JL,ICH,KSAT)*XXW(2,JL,IPF)+
     *               CFW(3,JL,ICH,KSAT)*XXW(3,JL,IPF)+
     *               CFW(4,JL,ICH,KSAT)*XXW(4,JL,IPF)+
     *               CFW(5,JL,ICH,KSAT)*XXW(5,JL,IPF)+
     *               CFW(6,JL,ICH,KSAT)*XXW(6,JL,IPF)+
     *               CFW(7,JL,ICH,KSAT)*XXW(7,JL,IPF)+
     *               CFW(8,JL,ICH,KSAT)*XXW(8,JL,IPF)+
     *               CFW(9,JL,ICH,KSAT)*XXW(9,JL,IPF))
 122       CONTINUE
 123  CONTINUE
      DO 126 JL=NLEVW,NJPLEV         !    NOTE START LEVEL
           DO 124 J=1,KNCHPF
                OPDPA(J)=OPDPA(J) + ZOPDP(J,JL)
                OPDP(J,JL)=OPDP(J,JL)+OPDPA(J)
 124       CONTINUE
 126  CONTINUE
C
C*         1.3  OZONE
C
      DO 136 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 134 JL=1,NJPLEV
                OPDP(J,JL)=OPDP(J,JL)+
     *         XXO(1,IPF)*(1.+XPATH1(IPF)*
     *         CFO(3,JL,ICH,KSAT))*CFO(1,JL,ICH,KSAT)+
     *         XXO(2,IPF)*(1.+XPATH1(IPF)*
     *         CFO(4,JL,ICH,KSAT))*CFO(2,JL,ICH,KSAT)
 134       CONTINUE
 136  CONTINUE
C
C     -----------------------------------------------------------------
C*         2.   APPLY GAMMA CORRECTIONS AND CHANGE TO +VE OPT DEPTH.
C               ----- ----- ----------- --- ------ -- --- --- ------
 200  CONTINUE
      DO 220 J=1,KNCHPF
           ICH=KCHAN(J)
           DO 210 JL=1,NJPLEV
                OPDP(J,JL)=-OPDP(J,JL)*GAMMA(ICH,KSAT)
 210       CONTINUE
 220  CONTINUE
C                    CHECK FOR REASONABLE VALUE
      DO 240 JL=1,NJPLEV
           DO 230 J=1,KNCHPF
                IF (JL.EQ.1) THEN
                     IF (OPDPREF5(J,JL).LT.0.) OPDP(J,JL)=0.
                ELSE
                     IF (OPDPREF5(J,JL).LT.OPDP5(J,JL)) THEN
                           OPDP(J,JL)=OPDP(J,JL-1)
                     ENDIF
                ENDIF
 230       CONTINUE
 240  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   LIQUID WATER (MICROWAVE CHANNELS).
C               ------ ----- ---------- ---------
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
C
      RETURN
      END



