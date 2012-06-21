      SUBROUTINE OPDEPTL(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,SQQA,
     * SQQO,XXM,XXW,XXO,OPDP5,OPDPREF5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5,
     * SQTPTH)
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
C          *CALL* *OPDEPTL(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,SQQA,SQQO,XXM,
C                         XXW,XXO,OPDP5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)*
C               *KNPF*  -  INPUT NUMBER OF CHANNELS
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*  - INPUT SATELLITE INDEX.
C               *OPDP*  - OUTPUT TL OF OPTICAL DEPTHS.
C               *SQQ*   - INPUT TL OF SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *SQQA*  -INPUT TL OF PATH*(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQO*  - INPUT TL OF SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN OZONE ABOVE EACH LEVEL)
C               *XXM*   - INPUT TL OF FUNCTIONS OF PROFILE FOR MIXED GAS CALC
C               *XXW*   - INPUT TL OF FUNCTIONS OF PROFILE FOR WATER VAP CALC
C               *XXO*   - INPUT TL OF FUNCTIONS OF PROFILE FOR OZONE CALC
C               *OPDP5* - INPUT OPTICAL DEPTHS.
C               *OPDPREF5* - INPUT OPTICAL DEPTHS KEPT.
C               *SQQ5*  - INPUT SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                         TOTAL COLUMN WATER VAPOUR ABOVE EACH LEVEL)
C               *SQQA5* - PATH*(TOTAL COLUMN WV ABOVE EACH LEVEL)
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
C          04/03/92. JRE. CHANGE TO +VE OPT DEPTH AND ADD TRAPS
C          04/09/92. FOR VERSION 2. MOVE IO TO ARGUMENTS, ADD SAT INDEX,
C          15/08/97  CORRECT BUG IN CHECK OF +VE OPT DEP, K, TL, AD (ERIK)
C                    CHANGE INNER LOOPS (FASTER).
C          08/07/97  ADDED OZONE AND EXTENDED WATER VAPOUR
C         6/7/98    Improved vectorisation of routines (Roger)
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "tovchn.h"
#include "optdeptl.h"
#include "prfcon.h"
#include "taucfn.h"
#include "xxtautl.h"
#include "emismw.h"
C
      INTEGER, INTENT(IN) :: KNCHPF
      INTEGER, INTENT(IN) :: KCHAN(KNCHPF),KPROF(KNCHPF)
      REAL SQTPTH(JPPF)
      REAL ZOPDP(KNCHPF,NJPLEV)
      LOGICAL LINFRD
C
      OPDPA(:) = 0.
      OPDP(:,:) = 0.
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ------- ------- ------ -------
C*         1.1  UNIFORMLY MIXED GASES
C
      DO J=1,KNCHPF
        ICH=KCHAN(J)
        IPF=KPROF(J)
        LINFRD = .FALSE.
        IF(ICH.LE.JPHIR+JPMSU+JPSSU)LINFRD = .TRUE.
!        IF(MPOL(ICH,KSAT).EQ.0 .OR. 
!     *    (ICH.GT.JPHIR .AND. ICH.LT.(JPHIR+JPMSU)))LINFRD = .TRUE.        
        DO JL=1,NJPLEV
          IF(LINFRD)THEN
            SQQQ5 = SQQ5(JL,IPF)             ! IR PREDICTORS
            ZXW55 = XXW5(JL,IPF,5)
            ZXW65 = XXW5(JL,IPF,6)
            ZXW75 = XXW5(JL,IPF,7)
            SQQQ  = SQQ(JL,IPF)              ! TL OF HIRS PREDICTORS
            ZXW5  = XXW(JL,IPF,5)
            ZXW6  = XXW(JL,IPF,6)
            ZXW7  = XXW(JL,IPF,7)
          ELSE
            SQQQ5 = SQQA5(JL,IPF)            ! MWAVE PREDICTORS
            ZXW55 = XXW5(JL,IPF,5)/SQTPTH(IPF)
            ZXW65 = XXW5(JL,IPF,6)/SQTPTH(IPF)
            ZXW75 = XXW5(JL,IPF,7)/SQTPTH(IPF)
            SQQQ  = SQQA(JL,IPF)            ! TL of AMSU PREDICTORS
            ZXW5  = XXW(JL,IPF,5)/SQTPTH(IPF)
            ZXW6  = XXW(JL,IPF,6)/SQTPTH(IPF)
            ZXW7  = XXW(JL,IPF,7)/SQTPTH(IPF)
          ENDIF
          ZOPDP(J,JL)=CFM(JL,ICH,KSAT,1)*XXM(JL,IPF,1)+
     *                CFM(JL,ICH,KSAT,2)*XXM(JL,IPF,2)+
     *                CFM(JL,ICH,KSAT,3)*XXM(JL,IPF,3)+
     *                CFM(JL,ICH,KSAT,4)*XXM(JL,IPF,4)+
     *                CFM(JL,ICH,KSAT,5)*XXM(JL,IPF,5)+
     *                CFM(JL,ICH,KSAT,6)*XXM(JL,IPF,6)+
     *                CFM(JL,ICH,KSAT,7)*XXM(JL,IPF,7)+
     *                CFM(JL,ICH,KSAT,8)*XXM(JL,IPF,8)+
     *                CFM(JL,ICH,KSAT,9)*XXM(JL,IPF,9)
C
C*         1.2  WATER VAPOUR
C
          ZOPDP(J,JL) = ZOPDP(J,JL) + SQQQ*(
     *               CFW(JL,ICH,KSAT,1)*XXW5(JL,IPF,1)+
     *               CFW(JL,ICH,KSAT,2)*XXW5(JL,IPF,2)+
     *               CFW(JL,ICH,KSAT,3)*XXW5(JL,IPF,3)+
     *               CFW(JL,ICH,KSAT,4)*XXW5(JL,IPF,4)+
     *               CFW(JL,ICH,KSAT,5)*ZXW55+
     *               CFW(JL,ICH,KSAT,6)*ZXW65+
     *               CFW(JL,ICH,KSAT,7)*ZXW75+
     *               CFW(JL,ICH,KSAT,8)*XXW5(JL,IPF,8)+
     *               CFW(JL,ICH,KSAT,9)*XXW5(JL,IPF,9)+
     *               CFW(JL,ICH,KSAT,10)) + SQQQ5*(
     *               CFW(JL,ICH,KSAT,1)*XXW(JL,IPF,1)+
     *               CFW(JL,ICH,KSAT,2)*XXW(JL,IPF,2)+
     *               CFW(JL,ICH,KSAT,3)*XXW(JL,IPF,3)+
     *               CFW(JL,ICH,KSAT,4)*XXW(JL,IPF,4)+
     *               CFW(JL,ICH,KSAT,5)*ZXW5+
     *               CFW(JL,ICH,KSAT,6)*ZXW6+
     *               CFW(JL,ICH,KSAT,7)*ZXW7+
     *               CFW(JL,ICH,KSAT,8)*XXW(JL,IPF,8)+
     *               CFW(JL,ICH,KSAT,9)*XXW(JL,IPF,9))
C
C*         1.3  OZONE (only for HIRS)
C
          IF(LINFRD.AND.ICH.LT.JPHIR) THEN
            ZOPDP(J,JL) = ZOPDP(J,JL) + SQQO(JL,IPF)*(
     *               CFO(JL,ICH,KSAT,1)*XXO5(JL,IPF,1)+
     *               CFO(JL,ICH,KSAT,2)*XXO5(JL,IPF,2)+
     *               CFO(JL,ICH,KSAT,3)*XXO5(JL,IPF,3)+
     *               CFO(JL,ICH,KSAT,4)*XXO5(JL,IPF,4)+
     *               CFO(JL,ICH,KSAT,5)*XXO5(JL,IPF,5)+
     *               CFO(JL,ICH,KSAT,6)*XXO5(JL,IPF,6)+
     *               CFO(JL,ICH,KSAT,7)*XXO5(JL,IPF,7)+
     *               CFO(JL,ICH,KSAT,8)*XXO5(JL,IPF,8)+
     *               CFO(JL,ICH,KSAT,9)*XXO5(JL,IPF,9)+
     *               CFO(JL,ICH,KSAT,10)) + SQQO5(JL,IPF)*(
     *               CFO(JL,ICH,KSAT,1)*XXO(JL,IPF,1)+
     *               CFO(JL,ICH,KSAT,2)*XXO(JL,IPF,2)+
     *               CFO(JL,ICH,KSAT,3)*XXO(JL,IPF,3)+
     *               CFO(JL,ICH,KSAT,4)*XXO(JL,IPF,4)+
     *               CFO(JL,ICH,KSAT,5)*XXO(JL,IPF,5)+
     *               CFO(JL,ICH,KSAT,6)*XXO(JL,IPF,6)+
     *               CFO(JL,ICH,KSAT,7)*XXO(JL,IPF,7)+
     *               CFO(JL,ICH,KSAT,8)*XXO(JL,IPF,8)+
     *               CFO(JL,ICH,KSAT,9)*XXO(JL,IPF,9))
          ENDIF
        ENDDO
      ENDDO
 
      DO JL=1,NJPLEV
        DO J=1,KNCHPF
          ICH=KCHAN(J)
C     -----------------------------------------------------------------
C          2.   COMPUTE LAYER TO SPACE OPTICAL DEPTHS
C               ------- ----- -- ----- ------- ------
          OPDPA(J) = OPDPA(J) + ZOPDP(J,JL)
          OPDP(J,JL) = OPDP(J,JL) + OPDPA(J)
C     -----------------------------------------------------------------
C*         3.   APPLY GAMMA CORRECTIONS AND CHANGE TO +VE OPT DEPTH.
C               ----- ----- ----------- --- ------ -- --- --- ------
          OPDP(J,JL)=-OPDP(J,JL)*GAMMA(ICH,KSAT)
C     ------------------------------------------------------------------
C          4.  CHECK FOR REASONABLE VALUE
C              ----- --- ---------- -----
          IF(JL.EQ.1) THEN
            IF(OPDPREF5(J,JL).LT.0.) OPDP(J,JL)=0.
          ELSE
            IF(OPDPREF5(J,JL).LT.OPDP5(J,JL)) THEN
              OPDP(J,JL)=OPDP(J,JL-1)
            ENDIF
          ENDIF
C
        ENDDO    ! End of channel/profile loop
      ENDDO      ! End of level loop
C
C     -----------------------------------------------------------------
C*         5.   LIQUID WATER (MICROWAVE CHANNELS).
C               ------ ----- ---------- ---------
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
C
      RETURN
      END
