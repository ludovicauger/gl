      SUBROUTINE SOPDEPK(KCHAN,KPROF,JPCHAN,KSAT,POPDP,
     *                   PSQQ,PXXM,PXXW,PXXO,PXXCW,
     *                   POPDP5,PSQQ5,PXXM5,PXXW5,PXXO5,PXXCW5,KFLCW5)
C
C**** *OPDEPK* - K OF CALCULATION OF OPTICAL DEPTHS.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE
C          TO CALCULATE OPTICAL DEPTHS FOR A NUMBER OF CHANNELS
C          AND PROFILES FROM EVERY PRESSURE LEVEL TO SPACE.
C
C**   INTERFACE.
C     ----------
C       *CALL* *OPDEPK(KCHAN,KPROF,JPCHAN,KSAT,PPDP,*
C                       *PSQQ,PXXM,PXXW,PXXO,PXXCW,KFLCW,*
C                       *POPDP5,PSQQ5,PXXM5,PXXW5,PXXO5)*
C               *KCHAN* - INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* - INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *JPCHAN* - INPUT NUMBER OF RADIANCES 
C               *KSAT*  - INPUT SATELLITE INDEX.
C               *POPDP*  - INPUT K OF OPTICAL DEPTHS.
C               *PSQQ*   - OUTPUT K OF SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *PXXM*   - OUTPUT K OF FUNCTIONS OF PROFILE FOR MIXED GAS CALC
C               *PXXW*   - OUTPUT K OF FUNCTIONS OF PROFILE FOR WATER VAP CALC
C               *PXXO*   - OUTPUT K OF FUNCTIONS OF PROFILE FOR OZONE CALC
C               *PXXCW*  - OUTPUT K OF FUNCTIONS OF PROFILE FOR CLOUD LIQ CALC
C               *POPDP5* - INPUT OPTICAL DEPTHS.
C               *PSQQ5*  - INPUT SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *PXXM5*  - INPUT FUNCTIONS OF PROFILE FOR MIXED GAS CALC
C               *PXXW5*  - INPUT FUNCTIONS OF PROFILE FOR WATER VAP CALC
C               *PXXO5*  - INPUT FUNCTIONS OF PROFILE FOR OZONE CALC
C               *PXXCW5*  - INPUT FUNCTIONS OF PROFILE FOR CLOUD LIQ CALC
C               *KFLCW5*  - FLAG TO SWITCH ON CLOUD WATER CALC.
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
C          04/03/92. CHANGE TO +VE OPT DEPTH AND ADD TRAPS
C          04/09/92. VERSION 2 CHANGES.  MOVE IO TO ARGUMENTS, ADD SAT INDEX,
C                    REVERSE LOOP ORDERS (FASTER).
C          22/07/93. CHANGES FOR RTATOV. ADD CLW.
C          27/03/95. ADD SSM/I OPTION (L.PHALIPPOU)
C          28/07/98. LOOP OPTIMISATION (E.GERARD)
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
#include "Staucfn.h"
#include "Sssmifrq.h"
C
      REAL POPDP(JPCHPF,*),POPDP5(JPCHPF,*)
      REAL PSQQ5(JPLEV,*),PXXM5(JPCOFM,JPLEV,*),
     *PXXW5(JPCOFW,JPLEV,*),PXXO5(2,*),PXXCW5(2,JPLEV,*)
      REAL PSQQ(JPLEV,*),PXXM(JPCOFM,JPLEV,*),
     *PXXW(JPCOFW,JPLEV,*),PXXO(2,*),PXXCW(2,JPLEV,*)
      INTEGER KCHAN(*),KPROF(*)
      REAL ZOPDPB(JPCHPF,JPLEV),ZOPDPA(JPCHPF)
      REAL ZSQQ(JPCHPF)
C
C     -----------------------------------------------------------------
C          4.   CHECK FOR REASONABLE VALUE.
C               ----- --- ---------- -----
 400  CONTINUE
      DO 440 J=1,NCHAN
           DO 430 JL=1,JPLEV
                IF (JL.EQ.1) THEN
                     IF (POPDP5(J,JL).LT.0.) POPDP(J,JL)=0.
                ELSE
                     IF (POPDP5(J,JL).LT.POPDP5(J,JL-1)) THEN
                          POPDP(J,JL-1)=POPDP(J,JL-1)+POPDP(J,JL)
                          POPDP(J,JL)=0.
                     ENDIF
                ENDIF
 430       CONTINUE
 440  CONTINUE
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
C*         3.   LIQUID WATER (MICROWAVE CHANNELS).
C               ------ ----- ---------- ---------
 300  CONTINUE
C     IF (KFLCW5.NE.0) THEN
C
      DO 310 J=1,NCHAN
           ZOPDPA(J)=0.
 310  CONTINUE
      DO 360 J=1,NCHAN
           DO 370 JL=JPLEV,1,-1
                ZOPDPA(J)=ZOPDPA(J)+POPDP(J,JL)
                ZOPDPB(J,JL)=ZOPDPA(J)
 370       CONTINUE
 360  CONTINUE
      DO 350 J=1,NCHAN
         ICH=KCHAN(J)
         IPF=KPROF(J)
         ZFRQMIC2=FRQMIC2(ICH,KSAT)
           DO 340 JL=1,JPLEV
              ZDEN=1./(ZFRQMIC2+PXXCW5(1,JL,IPF))
              PXXCW(2,JL,J)=PXXCW(2,JL,J)+ZFRQMIC2*ZDEN*ZOPDPB(J,JL)
              PXXCW(1,JL,J)=PXXCW(1,JL,J)-
     *                 ZFRQMIC2*ZDEN*ZOPDPB(J,JL)*ZDEN*PXXCW5(2,JL,IPF)
 340       CONTINUE
 350  CONTINUE
C
C     ENDIF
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
C*         1.   CALCULATE GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ------- ------- ------ -------
 100  CONTINUE
C
C*         1.3  OZONE
C
C     (not needed for SSM/I)
      IF ( JPISET .NE. 2 ) THEN 
        DO 136 J=1,NCHAN
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 134 JL=1,JPLEV
                PXXO(1,J)=PXXO(1,J)+
     *       (1.+XPATH1(IPF)*CFO(3,JL,ICH,KSAT))*
     *       CFO(1,JL,ICH,KSAT)*POPDP(J,JL)
                PXXO(2,J)=PXXO(2,J)+
     *       (1.+XPATH1(IPF)*CFO(4,JL,ICH,KSAT))*
     *       CFO(2,JL,ICH,KSAT)*POPDP(J,JL)
 134       CONTINUE
 136    CONTINUE
      ENDIF
C
C*         1.2  WATER VAPOUR
C
      DO 121 J=1,NCHAN
           ZOPDPA(J)=0.
 121  CONTINUE
      DO 123 J=1,NCHAN
           ICH=KCHAN(J)
           IPF=KPROF(J)
           DO 122 JL=JPLEV,NLEVW,-1         !    NOTE START LEVEL
                ZOPDPB(J,JL)=
     *               CFW(1,JL,ICH,KSAT)*PXXW5(1,JL,IPF)+
     *               CFW(2,JL,ICH,KSAT)*PXXW5(2,JL,IPF)+
     *               CFW(3,JL,ICH,KSAT)*PXXW5(3,JL,IPF)+
     *               CFW(4,JL,ICH,KSAT)*PXXW5(4,JL,IPF)+
     *               CFW(5,JL,ICH,KSAT)*PXXW5(5,JL,IPF)+
     *               CFW(6,JL,ICH,KSAT)*PXXW5(6,JL,IPF)+
     *               CFW(7,JL,ICH,KSAT)*PXXW5(7,JL,IPF)+
     *               CFW(8,JL,ICH,KSAT)*PXXW5(8,JL,IPF)+
     *               CFW(9,JL,ICH,KSAT)*PXXW5(9,JL,IPF)+
     *               CFW(10,JL,ICH,KSAT)
 122       CONTINUE
 123  CONTINUE
      DO 125 J=1,NCHAN
           DO 126 JL=JPLEV,NLEVW,-1         !    NOTE START LEVEL
                IPF=KPROF(J)
                ZOPDPA(J)=ZOPDPA(J)+POPDP(J,JL)
                ZSQQ(J)=ZOPDPA(J)*ZOPDPB(J,JL)
                ZOPDPB(J,JL)=PSQQ5(JL,IPF)*ZOPDPA(J)
                PSQQ(JL,J)=PSQQ(JL,J) + ZSQQ(J)
 126       CONTINUE
 125  CONTINUE
      DO 128 J=1,NCHAN
           ICH=KCHAN(J)
           DO 127 JL=JPLEV,NLEVW,-1   ! NOTE START LEVEL
                PXXW(1,JL,J)=PXXW(1,JL,J)+
     *               CFW(1,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(2,JL,J)=PXXW(2,JL,J)+
     *               CFW(2,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(3,JL,J)=PXXW(3,JL,J)+
     *               CFW(3,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(4,JL,J)=PXXW(4,JL,J)+
     *               CFW(4,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(5,JL,J)=PXXW(5,JL,J)+
     *               CFW(5,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(6,JL,J)=PXXW(6,JL,J)+
     *               CFW(6,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(7,JL,J)=PXXW(7,JL,J)+
     *               CFW(7,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(8,JL,J)=PXXW(8,JL,J)+
     *               CFW(8,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXW(9,JL,J)=PXXW(9,JL,J)+
     *               CFW(9,JL,ICH,KSAT)*ZOPDPB(J,JL)
 127       CONTINUE
 128  CONTINUE
C
C*         1.1  UNIFORMLY MIXED GASES
C
      DO 111 J=1,NCHAN
           ZOPDPA(J)=0.
 111  CONTINUE
      DO 112 J=1,NCHAN
           DO 113 JL=JPLEV,1,-1
                ZOPDPA(J)=ZOPDPA(J)+POPDP(J,JL)
                ZOPDPB(J,JL)=ZOPDPA(J)
 113       CONTINUE
 112  CONTINUE
      DO 116 J=1,NCHAN
           ICH=KCHAN(J)
           DO 114 JL=JPLEV,1,-1
                PXXM(1,JL,J)=PXXM(1,JL,J)+
     *              CFM(1,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(2,JL,J)=PXXM(2,JL,J)+
     *              CFM(2,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(3,JL,J)=PXXM(3,JL,J)+
     *              CFM(3,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(4,JL,J)=PXXM(4,JL,J)+
     *              CFM(4,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(5,JL,J)=PXXM(5,JL,J)+
     *              CFM(5,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(6,JL,J)=PXXM(6,JL,J)+
     *              CFM(6,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(7,JL,J)=PXXM(7,JL,J)+
     *              CFM(7,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(8,JL,J)=PXXM(8,JL,J)+
     *              CFM(8,JL,ICH,KSAT)*ZOPDPB(J,JL)
                PXXM(9,JL,J)=PXXM(9,JL,J)+
     *              CFM(9,JL,ICH,KSAT)*ZOPDPB(J,JL)
 114       CONTINUE
 116  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END
