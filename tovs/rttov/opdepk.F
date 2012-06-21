      SUBROUTINE OPDEPK(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,SQQA,
     *SQQO,XXM,XXW,XXO,OPDP5,OPDPREF5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)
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
C          *CALL* *OPDEPK(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,SQQA,SQQO,XXM,
C             *XXW,XXO,OPDP5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)*
C               *KNPF*  - INPUT NUMBER OF PROFILES
C               *KCHAN* - INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* - INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*  - INPUT SATELLITE INDEX.
C               *OPDP*  - INPUT K OF OPTICAL DEPTHS.
C               *SQQ*   - OUTPUT K OF SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C               *SQQA*  - OUTPUT K OF PATH*(TOTAL COLUMN WV ABOVE EACH L
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *SQQO*  - OUTPUT K OF SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN OZONE ABOVE EACH LEVEL)
C               *XXM*   - OUTPUT K OF FUNCTIONS OF PROFILE FOR MIXED GAS CALC
C               *XXW*   - OUTPUT K OF FUNCTIONS OF PROFILE FOR WATER VAP CALC
C               *XXO*   - OUTPUT K OF FUNCTIONS OF PROFILE FOR OZONE CALC
C               *OPDP5* - INPUT OPTICAL DEPTHS.
C               *OPDPREF5* - KEEP INPUT OPTICAL DEPTHS.
C               *SQQ5*  - INPUT SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *SQQA5*  - INPUT PATH*(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQO5* - INPUT SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN OZONE ABOVE EACH LEVEL)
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
C          07/7/97   ADDED OZONE AND EXTENDED WATER VAPOUR
C          14/7/98   RTTOV V5 (ROGER S)
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "tovchn.h"
#include "geopth.h"
#include "optdepk.h"
#include "prfcon.h"
#include "taucfn.h"
#include "xxtauk.h"
#include "emismw.h"
C
      INTEGER, INTENT(IN) :: KNCHPF
      INTEGER, INTENT(IN) :: KCHAN(KNCHPF),KPROF(KNCHPF)
      REAL ZOPDP(KNCHPF,NJPLEV)
      LOGICAL LINFRD
      OPDPA(:) = 0.
C
C     -----------------------------------------------------------------
C*         5.   LIQUID WATER (MICROWAVE CHANNELS).
C               ------ ----- ---------- ---------
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
      DO JL=NJPLEV,1,-1
         DO J=1,KNCHPF
           ICH = KCHAN(J)
           IPF = KPROF(J)
C         
C          4.   CHECK FOR REASONABLE VALUE
C               ----- --- ---------- -----
           IF(JL.EQ.1) THEN
             IF(OPDPREF5(J,JL).LT.0.) OPDP(J,JL)=0.
           ELSE
             IF(OPDPREF5(J,JL).LT.OPDP5(J,JL)) THEN
               OPDP(J,JL-1)=OPDP(J,JL-1)+OPDP(J,JL)
               OPDP(J,JL)=0.
             ENDIF
           ENDIF

C               RESET OPDEP5 IN CASE IT IS GOING TO BE USED AGAIN
C               -------------------------------------------------
           OPDP5(J,JL) = OPDPREF5(J,JL)
C
C*         3.   APPLY GAMMA CORRECTIONS AND CHANGE TO +VE OPT DEPTH.
C               ----- ----- ----------- --- ------ -- --- --- ------
           OPDP(J,JL)=-OPDP(J,JL)*GAMMA(ICH,KSAT)
           OPDPA(J)=OPDPA(J)+OPDP(J,JL)
           ZOPDP(J,JL)=OPDPA(J)
        ENDDO
      ENDDO
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ------- ------- ------ -------
C
C*         1.3  OZONE (for HIRS channels only)
C
      DO J=1,KNCHPF
        ICH = KCHAN(J)
        IPF = KPROF(J)
        LINFRD = .FALSE.
        IF(ICH.LE.JPHIR+JPMSU+JPSSU)LINFRD = .TRUE.        
!        IF(MPOL(ICH,KSAT).EQ.0 .OR. 
!     *    (ICH.GT.JPHIR .AND. ICH.LT.(JPHIR+JPMSU)))LINFRD = .TRUE.
        DO JL=NJPLEV,1,-1
          IF(LINFRD.AND.ICH.LT.JPHIR) THEN
            ZOK=CFO(JL,ICH,KSAT,1)*XXO5(JL,IPF,1)+
     *          CFO(JL,ICH,KSAT,2)*XXO5(JL,IPF,2)+
     *          CFO(JL,ICH,KSAT,3)*XXO5(JL,IPF,3)+
     *          CFO(JL,ICH,KSAT,4)*XXO5(JL,IPF,4)+
     *          CFO(JL,ICH,KSAT,5)*XXO5(JL,IPF,5)+
     *          CFO(JL,ICH,KSAT,6)*XXO5(JL,IPF,6)+
     *          CFO(JL,ICH,KSAT,7)*XXO5(JL,IPF,7)+
     *          CFO(JL,ICH,KSAT,8)*XXO5(JL,IPF,8)+
     *          CFO(JL,ICH,KSAT,9)*XXO5(JL,IPF,9)+
     *          CFO(JL,ICH,KSAT,10)
C     
            SQQO(JL,J) = SQQO(JL,J)+ZOPDP(J,JL)*ZOK
            ZOOK=SQQO5(JL,IPF)*ZOPDP(J,JL)
C                
            XXO(JL,J,1) = XXO(JL,J,1)+CFO(JL,ICH,KSAT,1)*ZOOK
            XXO(JL,J,2) = XXO(JL,J,2)+CFO(JL,ICH,KSAT,2)*ZOOK
            XXO(JL,J,3) = XXO(JL,J,3)+CFO(JL,ICH,KSAT,3)*ZOOK
            XXO(JL,J,4) = XXO(JL,J,4)+CFO(JL,ICH,KSAT,4)*ZOOK
            XXO(JL,J,5) = XXO(JL,J,5)+CFO(JL,ICH,KSAT,5)*ZOOK
            XXO(JL,J,6) = XXO(JL,J,6)+CFO(JL,ICH,KSAT,6)*ZOOK
            XXO(JL,J,7) = XXO(JL,J,7)+CFO(JL,ICH,KSAT,7)*ZOOK
            XXO(JL,J,8) = XXO(JL,J,8)+CFO(JL,ICH,KSAT,8)*ZOOK
            XXO(JL,J,9) = XXO(JL,J,9)+CFO(JL,ICH,KSAT,9)*ZOOK
          ENDIF
C
C*         1.2  WATER VAPOUR
C
          IF(LINFRD)THEN
            SQQQ5 = SQQ5(JL,IPF)             ! IR PREDICTORS
            XZW55 = XXW5(JL,IPF,5)
            XZW56 = XXW5(JL,IPF,6)
            XZW57 = XXW5(JL,IPF,7)
          ELSE
            SQQQ5 = SQQA5(JL,IPF)            ! MWAVE PREDICTORS
            XZW55 = XXW5(JL,IPF,5)/SQTPTH(IPF)
            XZW56 = XXW5(JL,IPF,6)/SQTPTH(IPF)
            XZW57 = XXW5(JL,IPF,7)/SQTPTH(IPF)
          ENDIF
          ZWK= CFW(JL,ICH,KSAT,1)*XXW5(JL,IPF,1)+
     *         CFW(JL,ICH,KSAT,2)*XXW5(JL,IPF,2)+
     *         CFW(JL,ICH,KSAT,3)*XXW5(JL,IPF,3)+
     *         CFW(JL,ICH,KSAT,4)*XXW5(JL,IPF,4)+
     *         CFW(JL,ICH,KSAT,5)*XZW55+
     *         CFW(JL,ICH,KSAT,6)*XZW56+
     *         CFW(JL,ICH,KSAT,7)*XZW57+
     *         CFW(JL,ICH,KSAT,8)*XXW5(JL,IPF,8)+
     *         CFW(JL,ICH,KSAT,9)*XXW5(JL,IPF,9)+
     *         CFW(JL,ICH,KSAT,10)
C     
          ZSQQ=ZOPDP(J,JL)*ZWK
          ZWWK = SQQQ5*ZOPDP(J,JL)
          ZWWK1 = SQQQ5*ZOPDP(J,JL)/SQTPTH(IPF)
C                 
          XXW(JL,J,1) = XXW(JL,J,1)+CFW(JL,ICH,KSAT,1)*ZWWK
          XXW(JL,J,2) = XXW(JL,J,2)+CFW(JL,ICH,KSAT,2)*ZWWK
          XXW(JL,J,3) = XXW(JL,J,3)+CFW(JL,ICH,KSAT,3)*ZWWK
          XXW(JL,J,4) = XXW(JL,J,4)+CFW(JL,ICH,KSAT,4)*ZWWK
          IF(LINFRD)THEN
            SQQ(JL,J)  = SQQ(JL,J) + ZSQQ
            XXW(JL,J,5) = XXW(JL,J,5)+CFW(JL,ICH,KSAT,5)*ZWWK
            XXW(JL,J,6) = XXW(JL,J,6)+CFW(JL,ICH,KSAT,6)*ZWWK
            XXW(JL,J,7) = XXW(JL,J,7)+CFW(JL,ICH,KSAT,7)*ZWWK
          ELSE
            SQQA(JL,J)  = SQQA(JL,J) + ZSQQ
            XXW(JL,J,5) = XXW(JL,J,5)+CFW(JL,ICH,KSAT,5)*ZWWK1
            XXW(JL,J,6) = XXW(JL,J,6)+CFW(JL,ICH,KSAT,6)*ZWWK1
            XXW(JL,J,7) = XXW(JL,J,7)+CFW(JL,ICH,KSAT,7)*ZWWK1
          ENDIF
          XXW(JL,J,8) = XXW(JL,J,8)+CFW(JL,ICH,KSAT,8)*ZWWK
          XXW(JL,J,9) = XXW(JL,J,9)+CFW(JL,ICH,KSAT,9)*ZWWK
C
C*         1.1  UNIFORMLY MIXED GASES
C
          ZMK=ZOPDP(J,JL)
          XXM(JL,J,1) = XXM(JL,J,1)+CFM(JL,ICH,KSAT,1)*ZMK
          XXM(JL,J,2) = XXM(JL,J,2)+CFM(JL,ICH,KSAT,2)*ZMK
          XXM(JL,J,3) = XXM(JL,J,3)+CFM(JL,ICH,KSAT,3)*ZMK
          XXM(JL,J,4) = XXM(JL,J,4)+CFM(JL,ICH,KSAT,4)*ZMK
          XXM(JL,J,5) = XXM(JL,J,5)+CFM(JL,ICH,KSAT,5)*ZMK
          XXM(JL,J,6) = XXM(JL,J,6)+CFM(JL,ICH,KSAT,6)*ZMK
          XXM(JL,J,7) = XXM(JL,J,7)+CFM(JL,ICH,KSAT,7)*ZMK
          XXM(JL,J,8) = XXM(JL,J,8)+CFM(JL,ICH,KSAT,8)*ZMK
          XXM(JL,J,9) = XXM(JL,J,9)+CFM(JL,ICH,KSAT,9)*ZMK
        ENDDO
      ENDDO
C
C     -----------------------------------------------------------------
C
      RETURN
      END
