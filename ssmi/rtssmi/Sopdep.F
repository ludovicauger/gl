      SUBROUTINE SOPDEP(KCHAN,KPROF,JPCHAN,KSAT,POPDP,
     *                 PSQQ,PXXM,PXXW,PXXO,PXXCW,KFLCW)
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
C          *CALL* *OPDEP(KCHAN,KPROF,JPCHAN,KSAT,POPDP,*
C                       *PSQQ,PXXM,PXXW,PXXO,PXXCW,KFLCW)*
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *KSAT*   - INPUT SATELLITE INDEX.
C               *POPDP*   - OUTPUT OPTICAL DEPTHS.
C               *PSQQ*    - SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                          TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *PXXM*    - FUNCTIONS OF PROFILE FOR MIXED GAS CALC.
C               *PXXW*    - FUNCTIONS OF PROFILE FOR WATER VAP CALC.
C               *PXXO*    - FUNCTIONS OF PROFILE FOR OZONE CALC.
C               *PXXCW*   - FUNCTIONS OF PROFILE FOR CLOUD WATER CALC.
C               *KFLCW*   - FLAG TO SWITCH ON CLOUD WATER CALC.
C
C     METHOD.
C     -------
C          FOR GASES:
C          SEE REFERENCE.
C          FOR CLOUD LIQUID WATER:
C          RAY, APPL.OPT., 11, 1836-1844 (1972)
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
C          22/07/93. CHANGES FOR RTATOV. ADD CLW.
C          27/03/95. ADD SSM/I OPTION (L.PHALIPPOU)
C          27/08/98. LOOP OPTIMISATION (E. GERARD)
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Stovchn.h"
#include "Sgeopth.h"
#include "Smsufrq.h"
#include "Sprfcon.h"
#include "Sssmifrq.h"
#include "Staucfn.h"
C
      REAL POPDP(JPCHPF,*)
      REAL PSQQ(JPLEV,*),PXXM(JPCOFM,JPLEV,*),
     *PXXW(JPCOFW,JPLEV,*),PXXO(2,*),PXXCW(2,JPLEV,*)
      INTEGER KCHAN(*),KPROF(*)
      REAL ZOPDPB(JPCHPF,JPLEV),ZOPDPA(JPCHPF)
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ------- ------- ------ -------
 100  CONTINUE
C
C*         1.1  UNIFORMLY MIXED GASES
C
      DO 111 J=1,NCHAN
           ZOPDPA(J)=0.
 111  CONTINUE
      DO 113 J=1,NCHAN
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 112 JL=1,JPLEV
                ZOPDPB(J,JL)=
     *               CFM(1,JL,ICH,KSAT)*PXXM(1,JL,IPF)+
     *               CFM(2,JL,ICH,KSAT)*PXXM(2,JL,IPF)+
     *               CFM(3,JL,ICH,KSAT)*PXXM(3,JL,IPF)+
     *               CFM(4,JL,ICH,KSAT)*PXXM(4,JL,IPF)+
     *               CFM(5,JL,ICH,KSAT)*PXXM(5,JL,IPF)+
     *               CFM(6,JL,ICH,KSAT)*PXXM(6,JL,IPF)+
     *               CFM(7,JL,ICH,KSAT)*PXXM(7,JL,IPF)+
     *               CFM(8,JL,ICH,KSAT)*PXXM(8,JL,IPF)+
     *               CFM(9,JL,ICH,KSAT)*PXXM(9,JL,IPF)+
     *               CFM(10,JL,ICH,KSAT)
                ZOPDPA(J)=ZOPDPA(J)+ZOPDPB(J,JL)
                POPDP(J,JL)=ZOPDPA(J)
 112       CONTINUE
 113  CONTINUE
C
C*         1.2  WATER VAPOUR
C
      DO 121 J=1,NCHAN
           ZOPDPA(J)=0.
 121  CONTINUE
      DO 123 J=1,NCHAN
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 122 JL=NLEVW,JPLEV             ! NOTE START LEVEL
                ZOPDPB(J,JL)=PSQQ(JL,IPF)*(
     *               CFW(1,JL,ICH,KSAT)*PXXW(1,JL,IPF)+
     *               CFW(2,JL,ICH,KSAT)*PXXW(2,JL,IPF)+
     *               CFW(3,JL,ICH,KSAT)*PXXW(3,JL,IPF)+
     *               CFW(4,JL,ICH,KSAT)*PXXW(4,JL,IPF)+
     *               CFW(5,JL,ICH,KSAT)*PXXW(5,JL,IPF)+
     *               CFW(6,JL,ICH,KSAT)*PXXW(6,JL,IPF)+
     *               CFW(7,JL,ICH,KSAT)*PXXW(7,JL,IPF)+
     *               CFW(8,JL,ICH,KSAT)*PXXW(8,JL,IPF)+
     *               CFW(9,JL,ICH,KSAT)*PXXW(9,JL,IPF)+
     *               CFW(10,JL,ICH,KSAT) )
                ZOPDPA(J)=ZOPDPA(J)+ZOPDPB(J,JL)
                POPDP(J,JL)=POPDP(J,JL)+ZOPDPA(J)
 122       CONTINUE
 123  CONTINUE
C
C*         1.3  OZONE 
C     (not needed for SSM/I)
      IF ( JPISET .NE. 2 ) THEN 
        DO 136 J=1,NCHAN
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 134 JL=1,JPLEV
               POPDP(J,JL)=POPDP(J,JL)+
     *         PXXO(1,IPF)*(1.+XPATH1(IPF)*
     *         CFO(3,JL,ICH,KSAT))*CFO(1,JL,ICH,KSAT)+
     *         PXXO(2,IPF)*(1.+XPATH1(IPF)*
     *         CFO(4,JL,ICH,KSAT))*CFO(2,JL,ICH,KSAT)
 134       CONTINUE
 136    CONTINUE
      ENDIF
C
C     -----------------------------------------------------------------
C*         2.   APPLY GAMMA CORRECTIONS AND CHANGE TO +VE OPT DEPTH.
C               ----- ----- ----------- --- ------ -- --- --- ------
 200  CONTINUE
      DO 220 J=1,NCHAN
           ICH=KCHAN(J)
           DO 210 JL=1,JPLEV
                POPDP(J,JL)=-POPDP(J,JL)*GAMMA(ICH,KSAT)
 210       CONTINUE
 220  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   LIQUID WATER (MICROWAVE CHANNELS).
C               ------ ----- ---------- ---------
 300  CONTINUE
C     IF (KFLCW.NE.0) THEN
C
      DO 310 J=1,NCHAN
           ZOPDPA(J)=0.
 310  CONTINUE
      DO 350 J=1,NCHAN
         ICH=KCHAN(J)
         IPF=KPROF(J)
         ZFRQMIC2=FRQMIC2(ICH,KSAT)
            DO 340 JL=1,JPLEV
               ZOPDPB(J,JL)=ZFRQMIC2*PXXCW(2,JL,IPF)
     *                    /(ZFRQMIC2+PXXCW(1,JL,IPF))
                ZOPDPA(J)=ZOPDPA(J)+ZOPDPB(J,JL)
                POPDP(J,JL)=POPDP(J,JL)+ZOPDPA(J)
 340        CONTINUE
 350  CONTINUE
C      
C     ENDIF
C
C     -----------------------------------------------------------------
C
C     FROM NADIR TO ACTUAL PATH
      DO 390 J=1,NCHAN
        IPF=KPROF(J)
        DO 380 JL=1,JPLEV
          POPDP(J,JL)=POPDP(J,JL)*XPATH(IPF)
 380    CONTINUE
 390  CONTINUE       
C
C     -----------------------------------------------------------------
C          4.   CHECK FOR REASONABLE VALUE.
C               ----- --- ---------- -----
 400  CONTINUE
      DO 430 J=1,NCHAN
           POPDP(J,1)=MAX(0.,POPDP(J,1))
           DO 440 JL=2,JPLEV
                     POPDP(J,JL)=MAX(POPDP(J,JL-1),POPDP(J,JL))
 440       CONTINUE
 430  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



