      SUBROUTINE OPDEP(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,OPDPREF,SQQ,
     * SQQA,SQQO,XXM,XXW,XXO,SQTPTH)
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
C *CALL* *OPDEP(KNPF,KCHAN,KPROF,KNCHPF,KSAT,OPDP,SQQ,SQQA,SQQO,XXM,XXW,XXO)*
C               *KNPF*  -  INPUT NUMBER OF PROFILES
C               *KCHAN* -  INPUT ARRAY OF CHANNEL INDICES FOR EACH RAD
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES FOR EACH RAD
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (CHANS * PROFS).
C               *KSAT*   - INPUT SATELLITE INDEX.
C               *OPDP*   - OUTPUT OPTICAL DEPTHS.
C               *OPDPREF*- RETAINS OLD OPDEP VALUES FOR TL/AD/K
C               *SQQ*    - SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                          TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQA*   - PATH*(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQO*   - SQRT OF (SECANT(VIEW PATH AT SURFACE) *
C                          TOTAL COLUMN OZONE ABOVE EACH LEVEL)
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
C          7/7/97   ADDED OZONE, EXTENDED WATER VAPOUR 
C         15/8/97   Correct bug in adjoint of OPDEP (Erik)
C         6/7/98    Improved vectorisation of routines (Roger)
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "tovchn.h"
#include "optdep.h"
#include "prfcon.h"
#include "taucfn.h"
#include "xxtau.h"
#include "emismw.h"
C
      INTEGER, INTENT(IN) :: KNCHPF
      INTEGER, INTENT(IN) :: KCHAN(KNCHPF),KPROF(KNCHPF)
      REAL SQTPTH(JPPF)
      REAL ZOPDP(KNCHPF,NJPLEV)
      LOGICAL LINFRD
      OPDP(:,:) = 0.0
      OPDPA(:) = 0.0
C
C     -----------------------------------------------------------------
C*         1.   CALCULATE LAYER GASEOUS OPTICAL DEPTHS (* -1).
C               --------- ----- ------- ------- ------ -------
      DO J=1,KNCHPF
        ICH=KCHAN(J)
        IPF=KPROF(J)
        LINFRD = .FALSE.
        IF(ICH.LE.JPHIR+JPMSU+JPSSU)LINFRD = .TRUE.        
!        IF(MPOL(ICH,KSAT).EQ.0 .OR. 
!     *    (ICH.GT.JPHIR .AND. ICH.LT.(JPHIR+JPMSU)))LINFRD = .TRUE.
        DO JL=1,JPLEV
          IF(LINFRD)THEN
            SQQQ = SQQ(JL,IPF)             ! IR PREDICTORS
            ZXW5 = XXW(JL,IPF,5)
            ZXW6 = XXW(JL,IPF,6)
            ZXW7 = XXW(JL,IPF,7)
          ELSE
            SQQQ = SQQA(JL,IPF)            ! Mwave PREDICTORS (not MSU)
            ZXW5 = XXW(JL,IPF,5)/SQTPTH(IPF)
            ZXW6 = XXW(JL,IPF,6)/SQTPTH(IPF)
            ZXW7 = XXW(JL,IPF,7)/SQTPTH(IPF)
          ENDIF
C
C*         1.1  UNIFORMLY MIXED GASES
C
          ZOPDP(J,JL)=
     *               CFM(JL,ICH,KSAT,1)*XXM(JL,IPF,1)+
     *               CFM(JL,ICH,KSAT,2)*XXM(JL,IPF,2)+
     *               CFM(JL,ICH,KSAT,3)*XXM(JL,IPF,3)+
     *               CFM(JL,ICH,KSAT,4)*XXM(JL,IPF,4)+
     *               CFM(JL,ICH,KSAT,5)*XXM(JL,IPF,5)+
     *               CFM(JL,ICH,KSAT,6)*XXM(JL,IPF,6)+
     *               CFM(JL,ICH,KSAT,7)*XXM(JL,IPF,7)+
     *               CFM(JL,ICH,KSAT,8)*XXM(JL,IPF,8)+
     *               CFM(JL,ICH,KSAT,9)*XXM(JL,IPF,9)+
     *               CFM(JL,ICH,KSAT,10)
C
C*         1.2  WATER VAPOUR
C
          ZOPDP(J,JL)=ZOPDP(J,JL)+SQQQ*(
     *               CFW(JL,ICH,KSAT,1)*XXW(JL,IPF,1)+
     *               CFW(JL,ICH,KSAT,2)*XXW(JL,IPF,2)+
     *               CFW(JL,ICH,KSAT,3)*XXW(JL,IPF,3)+
     *               CFW(JL,ICH,KSAT,4)*XXW(JL,IPF,4)+
     *               CFW(JL,ICH,KSAT,5)*ZXW5+
     *               CFW(JL,ICH,KSAT,6)*ZXW6+
     *               CFW(JL,ICH,KSAT,7)*ZXW7+
     *               CFW(JL,ICH,KSAT,8)*XXW(JL,IPF,8)+
     *               CFW(JL,ICH,KSAT,9)*XXW(JL,IPF,9)+
     *               CFW(JL,ICH,KSAT,10) )
C
C*         1.3  OZONE  (only for IR channels)
C
          IF(LINFRD.AND.ICH.LT.JPHIR) THEN
            ZOPDP(J,JL)=ZOPDP(J,JL)+SQQO(JL,IPF)*(
     *               CFO(JL,ICH,KSAT,1)*XXO(JL,IPF,1)+
     *               CFO(JL,ICH,KSAT,2)*XXO(JL,IPF,2)+
     *               CFO(JL,ICH,KSAT,3)*XXO(JL,IPF,3)+
     *               CFO(JL,ICH,KSAT,4)*XXO(JL,IPF,4)+
     *               CFO(JL,ICH,KSAT,5)*XXO(JL,IPF,5)+
     *               CFO(JL,ICH,KSAT,6)*XXO(JL,IPF,6)+
     *               CFO(JL,ICH,KSAT,7)*XXO(JL,IPF,7)+
     *               CFO(JL,ICH,KSAT,8)*XXO(JL,IPF,8)+
     *               CFO(JL,ICH,KSAT,9)*XXO(JL,IPF,9)+
     *               CFO(JL,ICH,KSAT,10) )
          ENDIF
        ENDDO      ! End of level loop
      ENDDO    ! End of channel/profile loop

      DO JL=1,JPLEV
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
C               save old opdp-value in opdpref for use in ad,k,tl
          OPDPREF(J,JL) = OPDP(J,JL)
C     ------------------------------------------------------------------
C          4.  CHECK FOR REASONABLE VALUE
C              ----- --- ---------- -----
          IF(JL.EQ.1) THEN
            IF(OPDP(J,JL).LT.0.) THEN
              OPDP(J,JL)=0.
            ENDIF
          ELSE
            IF(OPDP(J,JL).LT.OPDP(J,JL-1)) THEN
              OPDP(J,JL)=OPDP(J,JL-1)
            ENDIF
          ENDIF
C
        ENDDO    ! End of channel/profile loop
      ENDDO      ! End of level loop
C 
C     -----------------------------------------------------------------
C*         4.   LIQUID WATER (MICROWAVE CHANNELS).
C               ------ ----- ---------- ---------
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
C
      RETURN
      END
