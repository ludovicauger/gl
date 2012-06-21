SUBROUTINE LWAI( KIDIA , KFDIA, KLON  , KLEV, PCLDLD, PCLDLU, PCLFR, AI, AIC)

!**** *LWAI*   - LONGWAVE RADIATION, CLOUD EFFECTS

!     PURPOSE.
!     --------
!           COMPUTES THE WEIGHTS OF THE BLACK BODY-DERIVED FLUXES
!           RADIANCES

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PCLDLD : (KLON,KLEV)         ; DOWNWARD EFFECTIVE CLOUD FRACTION
! PCLDLU : (KLON,KLEV)         ; UPWARD EFFECTIVE CLOUD FRACTION
! PCLFR  : (KLON,KLEV)         ; CLOUD FRACTIONAL COVER
!     ==== OUTPUTS ===
! AI
!                     1  ==>  UPWARD   FLUX TOTAL
!                     2  ==>  DOWNWARD FLUX TOTAL

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. INITIALIZES ALL FLUXES TO CLEAR-SKY VALUES
!          2. EFFECT OF ONE OVERCAST UNITY EMISSIVITY CLOUD LAYER
!          3. EFFECT OF SEMI-TRANSPARENT, PARTIAL OR MULTI-LAYERED
!     CLOUDS

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-07-14
!        JJ Morcrette         97-04-18   Cleaning
!        F. Chevallier        99-05 ai extraction
!        F. Chevallier        01-04 P. Raisanen overlap scheme
!        M. Janiskova         01-11 included safety checks for pclfr
!        D.Salmond & J.Hague  03-04 Optimisation
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOERAD   , ONLY : NOVLP
USE YOERDI   , ONLY : REPCLC
USE YOEPHLI  , ONLY : LRAISANEN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON



!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: PCLDLD(KLON,KLEV) , PCLDLU(KLON,KLEV) , PCLFR(KLON,KLEV)

REAL_B :: AI(KLON,KLEV+1,KLEV+1,1)
REAL_B :: AIC(KLON,KLEV+1)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZCLFR(KLON,KLEV)
REAL_B :: ZCLEAR(KLON) , ZCLOUD(KLON),  ZCLM(KLON,KLEV+1,KLEV+1)
REAL_B :: ZEMIS(KLON,KLEV)
REAL_B :: ZSUM(KLON)

REAL_B :: ZTMP1(KLON,KLEV+1)
REAL_B :: ZTMP3(KLON,KLEV+1)
REAL_B :: ZTMP4(KLON,KLEV+1)
REAL_B :: ZTMP5(KLON,KLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IMAXC, IMXM1, IMXP1, JK, JK1, JK2, JL, IKL

!     LOCAL REAL SCALARS
REAL_B :: ZCFRAC
REAL_B :: ZTR1, ZTR2, ZCADJ

!     ------------------------------------------------------------------

!*         1.     INITIALIZATION
!                 --------------

!100  CONTINUE

DO JL = KIDIA,KFDIA
  ZCLOUD(JL) = _ZERO_
ENDDO

!GM*******
IMAXC=KLEV
!GM*******


!     ------------------------------------------------------------------

!*         2.      EFFECT OF CLOUDINESS ON LONGWAVE FLUXES
!                  ---------------------------------------


IMXP1 = IMAXC + 1
IMXM1 = IMAXC - 1

!*         2.2     CLOUD COVER MATRIX
!                  ------------------

!*    ZCLM(JK1,JK2) IS THE OBSCURATION FACTOR BY CLOUD LAYERS BETWEEN
!     HALF-LEVELS JK1 AND JK2 AS SEEN FROM JK1

!220  CONTINUE

! warning: ZCLM(JL,KLEV+1,JK) is not initialized, because it is not used
! matrix notation for ZCLM is not standard, but:
!    z11  z21  z31  ...
!    z12  z22  z32  ...
!    z13  z23  z33  ...
!     :    :    :    :


!*         2.4     CLOUD COVER BELOW THE LEVEL OF CALCULATION
!                  ------------------------------------------

!240  CONTINUE

IF (LRAISANEN) THEN
!* maximum-random (Raisanen 1998)

  ZEMIS(:,:) = 0.
  DO JK = 1,KLEV
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      ZCLFR(JL,IKL) = PCLFR(JL,IKL)      
      IF (ZCLFR(JL,IKL) <= REPCLC) THEN
        ZCLFR(JL,IKL) = REPCLC
      ENDIF
      IF (ZCLFR(JL,IKL) >= _ONE_-REPCLC) THEN
        ZCLFR(JL,IKL) = _ONE_-REPCLC
      ENDIF
      ZEMIS(JL,JK) = PCLDLU(JL,JK) / ZCLFR(JL,IKL)
    ENDDO
  ENDDO

  DO JK = 1,KLEV-1
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      ZTMP1(JL,JK)=_ONE_/MAX(REPCLC,PCLDLU(JL,JK+1))
      ZCADJ = MIN(ZCLFR(JL,IKL),ZCLFR(JL,IKL-1))
      ZTMP3(JL,JK)=_ONE_/(1.-ZCLFR(JL,IKL-1))
      ZTMP4(JL,JK)=ZCADJ*(1.-ZEMIS(JL,JK+1))
      ZTMP5(JL,JK)=ZCLFR(JL,IKL)-ZCADJ
    ENDDO
  ENDDO

  DO JK1 = 2 , KLEV+1
    DO JL = KIDIA,KFDIA
      ZCLOUD(JL) = PCLDLU(JL,JK1-1)
      ZSUM(JL) = ZCLOUD(JL)
      ZCLM(JL,JK1-1,JK1) = ZSUM(JL)
    ENDDO
    DO JK = JK1 - 2 , 1 , -1
      IKL = KLEV+1 - JK
      DO JL = KIDIA,KFDIA
        ZTR1 = ZCLOUD(JL) * ZTMP1(JL,JK)
        ZTR2 = (1.-(ZSUM(JL)-ZCLOUD(JL))-ZTR1*ZCLFR(JL,IKL-1))*ZTMP3(JL,JK)
        ZCLOUD(JL) = ZEMIS(JL,JK)*(ZTMP4(JL,JK)*ZTR1 + ZTMP5(JL,JK)*ZTR2)
        ZSUM(JL) = ZSUM(JL) + ZCLOUD(JL)
        ZCLM(JL,JK,JK1 ) = ZSUM(JL)
      ENDDO
    ENDDO
  ENDDO

ELSE

  DO JK1 = 2 , KLEV+1
    DO JL = KIDIA,KFDIA
      ZCLEAR(JL)=_ONE_
      ZCLOUD(JL)=_ZERO_
    ENDDO

    DO JK = JK1 - 1 , 1 , -1
      DO JL = KIDIA,KFDIA
        IF (NOVLP == 1) THEN
!* maximum-random      Geleyn and Hollingsworth 1979
          ZCLEAR(JL)=ZCLEAR(JL)*(_ONE_-MAX(PCLDLU(JL,JK),ZCLOUD(JL)))&
           &/(_ONE_-MIN(ZCLOUD(JL),_ONE_-REPCLC))
          ZCLM(JL,JK,JK1) = _ONE_ - ZCLEAR(JL)
          ZCLOUD(JL) = PCLDLU(JL,JK)
        ELSEIF (NOVLP == 2) THEN
!* maximum
          ZCLOUD(JL) = MAX(ZCLOUD(JL) , PCLDLU(JL,JK))
          ZCLM(JL,JK,JK1) = ZCLOUD(JL)
        ELSEIF (NOVLP == 3) THEN
!* random
          ZCLEAR(JL) = ZCLEAR(JL)*(_ONE_ - PCLDLU(JL,JK))
          ZCLOUD(JL) = _ONE_ - ZCLEAR(JL)
          ZCLM(JL,JK,JK1) = ZCLOUD(JL)
        ENDIF
      ENDDO
    ENDDO

  ENDDO

ENDIF

!*         2.5     CLOUD COVER ABOVE THE LEVEL OF CALCULATION
!                  ------------------------------------------

!250  CONTINUE

IF (LRAISANEN) THEN
!* maximum-random (Raisanen 1998)

  ZEMIS(:,:) = 0.
  DO JK = 1,KLEV
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      ZEMIS(JL,JK) = PCLDLD(JL,JK) / ZCLFR(JL,IKL)
    ENDDO
  ENDDO

  DO JK = 2,KLEV
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      ZTMP1(JL,JK)=_ONE_/MAX(REPCLC,PCLDLD(JL,JK-1))
      ZCADJ = MIN(ZCLFR(JL,IKL),ZCLFR(JL,IKL+1))
      ZTMP3(JL,JK)=_ONE_/(1.-ZCLFR(JL,IKL+1))
      ZTMP4(JL,JK)=ZCADJ*(1.-ZEMIS(JL,JK-1))
      ZTMP5(JL,JK)=ZCLFR(JL,IKL)-ZCADJ
    ENDDO
  ENDDO

  DO JK1 = 1 , KLEV 
    DO JL = KIDIA,KFDIA
      ZCLOUD(JL) = PCLDLD(JL,JK1)
      ZSUM(JL) = ZCLOUD(JL)
      ZCLM(JL,JK1,JK1  ) = ZSUM(JL)
    ENDDO
    DO JK = JK1+1 , KLEV
      IKL = KLEV + 1 - JK
      DO JL = KIDIA,KFDIA
        ZTR1 = ZCLOUD(JL)*ZTMP1(JL,JK)
        ZTR2 = (1.-(ZSUM(JL)-ZCLOUD(JL))-ZTR1*ZCLFR(JL,IKL+1))*ZTMP3(JL,JK)
        ZCLOUD(JL) = ZEMIS(JL,JK)*(ZTMP4(JL,JK)*ZTR1 + ZTMP5(JL,JK)*ZTR2)
        ZSUM(JL) = ZSUM(JL) + ZCLOUD(JL)
        ZCLM(JL,JK,JK1 ) = ZSUM(JL)
      ENDDO
    ENDDO
  ENDDO

ELSE

  DO JK1 = 1 , KLEV
    DO JL = KIDIA,KFDIA
      ZCLEAR(JL)=_ONE_
      ZCLOUD(JL)=_ZERO_
    ENDDO

    DO JK = JK1 , KLEV
      DO JL = KIDIA,KFDIA
        IF (NOVLP == 1) THEN
!* maximum-random
          ZCLEAR(JL)=ZCLEAR(JL)*(_ONE_-MAX(PCLDLD(JL,JK),ZCLOUD(JL)))&
           &/(_ONE_-MIN(ZCLOUD(JL),_ONE_-REPCLC))
          ZCLM(JL,JK,JK1) = _ONE_ - ZCLEAR(JL)
          ZCLOUD(JL) = PCLDLD(JL,JK)
        ELSEIF (NOVLP == 2) THEN
!* maximum
          ZCLOUD(JL) = MAX(ZCLOUD(JL) , PCLDLD(JL,JK))
          ZCLM(JL,JK,JK1) = ZCLOUD(JL)
        ELSEIF (NOVLP == 3) THEN
!* random
          ZCLEAR(JL) = ZCLEAR(JL)*(_ONE_ - PCLDLD(JL,JK))
          ZCLOUD(JL) = _ONE_ - ZCLEAR(JL)
          ZCLM(JL,JK,JK1) = ZCLOUD(JL)
        ENDIF
      ENDDO
    ENDDO
  ENDDO

ENDIF

!*         3.      FLUXES FOR PARTIAL/MULTIPLE LAYERED CLOUDINESS
!                  ----------------------------------------------

!300  CONTINUE

DO JL = KIDIA,KFDIA
! AI(JL,1,KLEV+1,2) = _ZERO_
  AIC(JL,KLEV+1) = _ZERO_
ENDDO

!*         3.1     DOWNWARD FLUXES
!                  ---------------

!310  CONTINUE

DO JK1 = 1, KLEV 

!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

  DO JL = KIDIA,KFDIA
!   AI(JL,1,JK1,2) = (_ONE_ - ZCLM(JL,KLEV,JK1))
    AIC(JL,JK1) = (_ONE_ - ZCLM(JL,KLEV,JK1))

!*                 CONTRIBUTION FROM ADJACENT CLOUD

    AI(JL,JK1+1,JK1,1) = ZCLM(JL,JK1,JK1)
  ENDDO

!*                 CONTRIBUTION FROM OTHER CLOUDY FRACTIONS

  DO JK = JK1, KLEV-1
    DO JL = KIDIA,KFDIA
      ZCFRAC = ZCLM(JL,JK+1,JK1) - ZCLM(JL,JK,JK1)
      AI(JL,JK+2,JK1,1) =  ZCFRAC
    ENDDO
  ENDDO

ENDDO


!*         3.2     UPWARD FLUX AT THE SURFACE
!                  --------------------------

DO JL = KIDIA,KFDIA
  AI(JL,1,1,1) = _ONE_
ENDDO

!320  CONTINUE

!*         3.3     UPWARD FLUXES
!                  -------------

!330  CONTINUE

DO JK1 = 2 , KLEV+1

!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

  DO JL = KIDIA,KFDIA
    AI(JL,1,JK1,1) = (_ONE_ - ZCLM(JL,1,JK1))
  ENDDO

!*                 CONTRIBUTION FROM OTHER CLOUDY FRACTIONS

  DO JK = 2 , JK1-1
    DO JL = KIDIA,KFDIA
      ZCFRAC = ZCLM(JL,JK-1,JK1) - ZCLM(JL,JK,JK1)
      AI(JL,JK,JK1,1) = ZCFRAC
    ENDDO
  ENDDO

!*                 CONTRIBUTION FROM ADJACENT CLOUD

  DO JL = KIDIA,KFDIA
    AI(JL,JK1,JK1,1) =  ZCLM(JL,JK1-1,JK1)
  ENDDO

ENDDO

!-----------------------------------------------------------------------

RETURN
END SUBROUTINE LWAI
