      SUBROUTINE OPDEP(KCHAN,KPROF,KNCHPF,KSAT,OPDP,OPDPREF,
     *                 SQQ,XXM,XXW,XXO)
C
C**** *OPDEP* - CALCULATE OPTICAL DEPTHS.
C
C     PURPOSE.
C     --------
C          TO CALCULATE OPTICAL DEPTHS FOR A NUMBER OF CHANNELS
C          AND PROFILES FROM EVERY PRESSURE LEVEL TO SPACE.
C
C**   INTERFACE.
C     ----------
C          *CALL* *OPDEP(KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,XXM,XXW,XXO)*
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*   - INPUT SATELLITE INDEX.
C               *OPDP*   - OUTPUT OPTICAL DEPTHS.
C               *SQQ*    - SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                          TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *XXM*    - FUNCTIONS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - FUNCTIONS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - FUNCTIONS OF PROFILE FOR OZONE CALC.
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
C          04/03/92. CHANGE TO +VE OPT DEP AND ADD TRAPS
C          04/09/92. FOR VERSION 2. MOVE IO TO ARGUMENTS, ADD SAT INDEX,
C                    CHANGE INNER LOOPS (FASTER).
C          15/08/97  CORRECT BUG IN CHECK OF +VE OPT DEP, K, TL, AD (ERIK)
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "tovchn.h"
#include "geopth.h"
#include "optdep.h"
#include "prfcon.h"
#include "taucfn.h"
#include "xxtau.h"
C
      REAL ZOPDP(NJPCHPF,NJPLEV)
      INTEGER KCHAN(*),KPROF(*)
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ------- ------- ------ -------
 100  CONTINUE
      OPDP(:,:)=0.
C
C*         1.1  UNIFORMLY MIXED GASES
C
      DO 111 J=1,KNCHPF
           OPDPA(J)=0.
 111  CONTINUE
      DO 113 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 112 JL=1,JPLEV
                ZOPDP(J,JL)=
     *               CFM(1,JL,ICH,KSAT)*XXM(1,JL,IPF)+
     *               CFM(2,JL,ICH,KSAT)*XXM(2,JL,IPF)+
     *               CFM(3,JL,ICH,KSAT)*XXM(3,JL,IPF)+
     *               CFM(4,JL,ICH,KSAT)*XXM(4,JL,IPF)+
     *               CFM(5,JL,ICH,KSAT)*XXM(5,JL,IPF)+
     *               CFM(6,JL,ICH,KSAT)*XXM(6,JL,IPF)+
     *               CFM(7,JL,ICH,KSAT)*XXM(7,JL,IPF)+
     *               CFM(8,JL,ICH,KSAT)*XXM(8,JL,IPF)+
     *               CFM(9,JL,ICH,KSAT)*XXM(9,JL,IPF)+
     *               CFM(10,JL,ICH,KSAT)
 112       CONTINUE
 113  CONTINUE
      DO 116 JL=1,JPLEV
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
           DO 122 JL=NLEVW,JPLEV             ! NOTE START LEVEL
                ZOPDP(J,JL)=SQQ(JL,IPF)*(
     *               CFW(1,JL,ICH,KSAT)*XXW(1,JL,IPF)+
     *               CFW(2,JL,ICH,KSAT)*XXW(2,JL,IPF)+
     *               CFW(3,JL,ICH,KSAT)*XXW(3,JL,IPF)+
     *               CFW(4,JL,ICH,KSAT)*XXW(4,JL,IPF)+
     *               CFW(5,JL,ICH,KSAT)*XXW(5,JL,IPF)+
     *               CFW(6,JL,ICH,KSAT)*XXW(6,JL,IPF)+
     *               CFW(7,JL,ICH,KSAT)*XXW(7,JL,IPF)+
     *               CFW(8,JL,ICH,KSAT)*XXW(8,JL,IPF)+
     *               CFW(9,JL,ICH,KSAT)*XXW(9,JL,IPF)+
     *               CFW(10,JL,ICH,KSAT) )
 122       CONTINUE
 123  CONTINUE
      DO 126 JL=NLEVW,JPLEV             ! NOTE START LEVEL
           DO 124 J=1,KNCHPF
                OPDPA(J)=OPDPA(J)+ZOPDP(J,JL)
                OPDP(J,JL)=OPDP(J,JL)+OPDPA(J)
 124       CONTINUE
 126  CONTINUE
C
C*         1.3  OZONE
C
      DO 136 J=1,KNCHPF
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 134 JL=1,JPLEV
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
           DO 210 JL=1,JPLEV
                OPDP(J,JL)=-OPDP(J,JL)*GAMMA(ICH,KSAT)
 210       CONTINUE
 220  CONTINUE
C                    CHECK FOR REASONABLE VALUE
C                    SAVE OLD OPDP-VALUE IN OPDPREF FOR USE IN AD,K,TL
      OPDPREF(:,:)=OPDP(:,:)
      DO 240 JL=1,JPLEV
           DO 230 J=1,KNCHPF
                IF (JL.EQ.1) THEN
                     IF(OPDP(J,JL).LT.0.) THEN
                       OPDP(J,JL)=0.
                     ENDIF
                ELSE
                     IF(OPDP(J,JL).LT.OPDP(J,JL-1)) THEN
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



