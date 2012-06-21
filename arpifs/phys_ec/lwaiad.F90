SUBROUTINE LWAIAD ( KIDIA , KFDIA, KLON  , KLEV &
 &, PCLDLD5, PCLDLU5, PCLFR5, AI5 &
 &, PCLDLD , PCLDLU , PCLFR , AI)

!**** *LWAIAD*   -  LONGWAVE RADIATION, CLOUD EFFECTS
!                      (adjoint)

!     PURPOSE.
!     --------
!           COMPUTES THE WEIGHTS OF THE BLACK BODY-DERIVED FLUXES
!           RADIANCES

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PCLDLD5 : (KLON,KLEV)   DOWNWARD EFFECTIVE CLOUD FRACTION (Trajectory)
! PCLDLU5 : (KLON,KLEV)   UPWARD EFFECTIVE CLOUD FRACTION   (Trajectory)
! PCLFR5  : (KLON,KLEV)   CLOUD FRACTIONAL COVER (Trajectory)
! PCLDLD : (KLON,KLEV)    DOWNWARD EFFECTIVE CLOUD FRACTION
! PCLDLU : (KLON,KLEV)    UPWARD EFFECTIVE CLOUD FRACTION
! PCLFR  : (KLON,KLEV)    CLOUD FRACTIONAL COVER

!     ==== OUTPUTS ===
! AI5                     (Trajectory)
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
!             CLOUDS

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!       M. Janiskova  2000-01     adjoint of lwai 

!     MODIFICATIONS.
!     --------------
!       M. Janiskova  2001-05  TL of Raisanen overlap scheme
!       M. Janiskova  2001-11  included safety checks for pclfr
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

REAL_B :: PCLDLD5(KLON,KLEV) , PCLDLU5(KLON,KLEV), PCLFR5(KLON,KLEV)
REAL_B :: AI5(KLON,2,KLEV+1,KLEV+1)

REAL_B :: PCLDLD(KLON,KLEV) , PCLDLU(KLON,KLEV), PCLFR(KLON,KLEV)
REAL_B :: AI(KLON,2,KLEV+1,KLEV+1)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZCLFR5(KLON,KLEV)
REAL_B :: ZCLEAR5(KLON,KLEV+1,KLEV+1) , ZCLOUD5(KLON,KLEV+1,KLEV+1)
REAL_B :: ZCLM5(KLON,KLEV+1,KLEV+1)
REAL_B :: ZNUM5(KLON,KLEV+1,KLEV+1) , ZDEN5(KLON,KLEV+1,KLEV+1)
REAL_B :: ZCLEARA5(KLON,KLEV+1,KLEV+1),ZCLOUDA5(KLON,KLEV+1,KLEV+1)
REAL_B :: ZSUMA5(KLON,KLEV+1,KLEV+1), ZSUMB5(KLON,KLEV+1,KLEV+1)
REAL_B :: ZTR15(KLON,KLEV+1,KLEV+1) , ZTR25(KLON,KLEV+1,KLEV+1)
REAL_B :: ZEMISA5(KLON,KLEV), ZTRMA5(KLON,KLEV), ZCADJA5(KLON,KLEV)
REAL_B :: ZEMISB5(KLON,KLEV), ZTRMB5(KLON,KLEV), ZCADJB5(KLON,KLEV)

REAL_B :: ZCLFR(KLON,KLEV)
REAL_B :: ZCLEAR(KLON) , ZCLOUD(KLON),  ZCLM(KLON,KLEV+1,KLEV+1)
REAL_B :: ZSUM(KLON), ZEMIS(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IMAXC, IMXM1, IMXP1, JK, JK1, JK2, JL, IKL

!     LOCAL REAL SCALARS
REAL_B :: ZCFRAC, ZNUM, ZDEN, ZCFRAC5 
REAL_B :: ZTRM, ZTR1, ZTR2, ZCADJ

!     ------------------------------------------------------------------

!*         1.     INITIALIZATION
!                 --------------

!100  CONTINUE

ZCLOUD5(:,:,:) = _ZERO_ 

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

DO JK1 = 1 , KLEV+1
  DO JK2 = 1 , KLEV+1
    DO JL = KIDIA,KFDIA
      ZCLM5(JL,JK1,JK2) = _ZERO_
    ENDDO
  ENDDO
ENDDO


!*         2.4     CLOUD COVER BELOW THE LEVEL OF CALCULATION
!                  ------------------------------------------

!240  CONTINUE

IF (LRAISANEN) THEN

!* maximum-random (Raisanen 1998)

  ZEMISB5(:,:) = _ZERO_
  DO JK = 1,KLEV
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      ZCLFR5(JL,IKL) = PCLFR5(JL,IKL)
      IF (ZCLFR5(JL,IKL) <= REPCLC) THEN
        ZCLFR5(JL,IKL) = REPCLC
      ENDIF
      IF (ZCLFR5(JL,IKL) >= _ONE_-REPCLC) THEN
        ZCLFR5(JL,IKL) = _ONE_-REPCLC
      ENDIF
      ZEMISB5(JL,JK) = PCLDLU5(JL,JK) / ZCLFR5(JL,IKL)
    ENDDO
  ENDDO
  DO JK1 = 2 , KLEV+1
    DO JL = KIDIA,KFDIA
      ZCLOUD5(JL,JK1,JK1-1) = PCLDLU5(JL,JK1-1)
      ZSUMB5(JL,JK1,JK1-1)  = ZCLOUD5(JL,JK1,JK1-1)
      ZCLM5(JL,JK1,JK1-1) = ZSUMB5(JL,JK1,JK1-1)
    ENDDO
    DO JK = JK1 - 2 , 1 , -1
      IKL = KLEV+1 - JK
      DO JL = KIDIA,KFDIA
        IF (PCLDLU5(JL,JK+1) <= REPCLC) THEN
          ZTRMB5(JL,JK) = REPCLC
        ELSE
          ZTRMB5(JL,JK) = PCLDLU5(JL,JK+1)
        ENDIF
        ZTR15(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK+1)/ZTRMB5(JL,JK)
        ZTR25(JL,JK1,JK) = (_ONE_-(ZSUMB5(JL,JK1,JK+1) &
          &   -ZCLOUD5(JL,JK1,JK+1))-ZTR15(JL,JK1,JK) &
          &   *ZCLFR5(JL,IKL-1))/(1.-ZCLFR5(JL,IKL-1))
        IF (ZCLFR5(JL,IKL) <= ZCLFR5(JL,IKL-1)) THEN
          ZCADJB5(JL,JK) = ZCLFR5(JL,IKL)
        ELSE
          ZCADJB5(JL,JK) = ZCLFR5(JL,IKL-1)
        ENDIF
        ZCLOUD5(JL,JK1,JK) = ZEMISB5(JL,JK) &
         &    *(ZCADJB5(JL,JK)*(_ONE_-ZEMISB5(JL,JK+1)) &
         &    *ZTR15(JL,JK1,JK)+(ZCLFR5(JL,IKL)-ZCADJB5(JL,JK)) &
         &    *ZTR25(JL,JK1,JK))

        ZSUMB5(JL,JK1,JK) = ZSUMB5(JL,JK1,JK+1) + ZCLOUD5(JL,JK1,JK)
        ZCLM5(JL,JK1,JK) = ZSUMB5(JL,JK1,JK)
      ENDDO
    ENDDO
  ENDDO

ELSE

  DO JK1 = 2 , KLEV+1
    DO JL = KIDIA,KFDIA
      ZCLEAR5(JL,JK1,JK1)=_ONE_
      ZCLOUD5(JL,JK1,JK1)=_ZERO_
    ENDDO

    DO JK = JK1 - 1 , 1 , -1
      DO JL = KIDIA,KFDIA
        IF (NOVLP == 1) THEN
!* maximum-random
          IF (PCLDLU5(JL,JK) >= ZCLOUD5(JL,JK1,JK+1)) THEN
            ZNUM5(JL,JK1,JK) = PCLDLU5(JL,JK)
          ELSE
            ZNUM5(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK+1)
          ENDIF
          IF (ZCLOUD5(JL,JK1,JK+1) <= _ONE_-REPCLC) THEN
            ZDEN5(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK+1)
          ELSE
            ZDEN5(JL,JK1,JK)= _ONE_-REPCLC
          ENDIF
          ZCLEAR5(JL,JK1,JK)=ZCLEAR5(JL,JK1,JK+1) &
           & *(_ONE_-ZNUM5(JL,JK1,JK))/(_ONE_-ZDEN5(JL,JK1,JK))
          ZCLM5(JL,JK1,JK) = _ONE_ - ZCLEAR5(JL,JK1,JK)
          ZCLOUD5(JL,JK1,JK) = PCLDLU5(JL,JK)
        ELSEIF (NOVLP == 2) THEN
!* maximum
          IF (PCLDLU5(JL,JK) >= ZCLOUD5(JL,JK1,JK+1)) THEN
            ZCLOUD5(JL,JK1,JK) = PCLDLU5(JL,JK)
          ELSE
            ZCLOUD5(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK+1)  
          ENDIF
          ZCLM5(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK)
        ELSEIF (NOVLP == 3) THEN
!* random
          ZCLEAR5(JL,JK1,JK) = ZCLEAR5(JL,JK1,JK+1) &
           & *(_ONE_ - PCLDLU5(JL,JK))
          ZCLOUD5(JL,JK1,JK) = _ONE_ - ZCLEAR5(JL,JK1,JK)
          ZCLM5(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK)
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

  ZEMISA5(:,:) = _ZERO_
  DO JK = 1,KLEV
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      ZEMISA5(JL,JK) = PCLDLD5(JL,JK) / ZCLFR5(JL,IKL)
    ENDDO
  ENDDO

  DO JK1 = 1 , KLEV
    DO JL = KIDIA,KFDIA
      ZCLOUDA5(JL,JK1,JK1) = PCLDLD5(JL,JK1)
      ZSUMA5(JL,JK1,JK1)   = ZCLOUDA5(JL,JK1,JK1)
      ZCLM5(JL,JK1,JK1)    = ZSUMA5(JL,JK1,JK1)
    ENDDO

    DO JK = JK1+1 , KLEV
      IKL = KLEV + 1 - JK
      DO JL = KIDIA,KFDIA
        IF (PCLDLD5(JL,JK-1) <= REPCLC) THEN
          ZTRMA5(JL,JK) = REPCLC
        ELSE
          ZTRMA5(JL,JK) = PCLDLD5(JL,JK-1)
        ENDIF
        ZTR15(JL,JK1,JK) = ZCLOUDA5(JL,JK1,JK-1)/ZTRMA5(JL,JK)
        ZTR25(JL,JK1,JK) = (_ONE_-(ZSUMA5(JL,JK1,JK-1) &
          &   -ZCLOUDA5(JL,JK1,JK-1))-ZTR15(JL,JK1,JK) &
          &   *ZCLFR5(JL,IKL+1))/(1.-ZCLFR5(JL,IKL+1))
        IF (ZCLFR5(JL,IKL) <= ZCLFR5(JL,IKL+1)) THEN
          ZCADJA5(JL,JK) = ZCLFR5(JL,IKL)
        ELSE
          ZCADJA5(JL,JK) = ZCLFR5(JL,IKL+1)
        ENDIF
        ZCLOUDA5(JL,JK1,JK) = ZEMISA5(JL,JK) &
         &    *(ZCADJA5(JL,JK)*(_ONE_-ZEMISA5(JL,JK-1)) &
         &    *ZTR15(JL,JK1,JK)+(ZCLFR5(JL,IKL)-ZCADJA5(JL,JK)) &
         &    *ZTR25(JL,JK1,JK))

        ZSUMA5(JL,JK1,JK) = ZSUMA5(JL,JK1,JK-1) + ZCLOUDA5(JL,JK1,JK)
        ZCLM5(JL,JK1,JK  ) = ZSUMA5(JL,JK1,JK)
      ENDDO
    ENDDO
  ENDDO

ELSE

  DO JK1 = 1 , KLEV
    DO JL = KIDIA,KFDIA
      ZCLEARA5(JL,JK1,JK1)=_ONE_
      ZCLOUDA5(JL,JK1,JK1)=_ZERO_
    ENDDO

    DO JK = JK1 , KLEV
      DO JL = KIDIA,KFDIA
        IF (JK /= JK1) THEN
          ZCLOUDA5(JL,JK1,JK)=ZCLOUD5(JL,JK1,JK-1)
          ZCLEARA5(JL,JK1,JK)=ZCLEAR5(JL,JK1,JK-1)
        ENDIF
        IF (NOVLP == 1) THEN
!* maximum-random
          IF (PCLDLD5(JL,JK) >= ZCLOUDA5(JL,JK1,JK)) THEN
            ZNUM5(JL,JK1,JK) = PCLDLD5(JL,JK)
          ELSE
            ZNUM5(JL,JK1,JK) = ZCLOUDA5(JL,JK1,JK)
          ENDIF
          IF (ZCLOUDA5(JL,JK1,JK) <= _ONE_-REPCLC) THEN
            ZDEN5(JL,JK1,JK) = ZCLOUDA5(JL,JK1,JK)
          ELSE
            ZDEN5(JL,JK1,JK) = _ONE_-REPCLC
          ENDIF
          ZCLEAR5(JL,JK1,JK)=ZCLEARA5(JL,JK1,JK) &
           & *(_ONE_-ZNUM5(JL,JK1,JK))/(_ONE_-ZDEN5(JL,JK1,JK))
          ZCLM5(JL,JK1,JK) = _ONE_ - ZCLEAR5(JL,JK1,JK)
          ZCLOUD5(JL,JK1,JK) = PCLDLD5(JL,JK)
        ELSEIF (NOVLP == 2) THEN
!* maximum
          IF (PCLDLD5(JL,JK) >= ZCLOUDA5(JL,JK1,JK)) THEN
            ZCLOUD5(JL,JK1,JK) = PCLDLD5(JL,JK)
          ELSE
            ZCLOUD5(JL,JK1,JK) = ZCLOUDA5(JL,JK1,JK)
          ENDIF
          ZCLM5(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK)
        ELSEIF (NOVLP == 3) THEN
!* random
          ZCLEAR5(JL,JK1,JK) = ZCLEARA5(JL,JK1,JK) &
           & *(_ONE_ - PCLDLD5(JL,JK))
          ZCLOUD5(JL,JK1,JK) = _ONE_ - ZCLEAR5(JL,JK1,JK)
          ZCLM5(JL,JK1,JK) = ZCLOUD5(JL,JK1,JK)
        ENDIF
      ENDDO
    ENDDO
  ENDDO

ENDIF

!*         3.      FLUXES FOR PARTIAL/MULTIPLE LAYERED CLOUDINESS
!                  ----------------------------------------------

!300  CONTINUE

AI5 = _ZERO_

!*         3.1     DOWNWARD FLUXES
!                  ---------------

!310  CONTINUE

DO JK1 = KLEV , 1 , -1

!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

  DO JL = KIDIA,KFDIA
    AI5(JL,2,1,JK1) = (_ONE_ - ZCLM5(JL,JK1,KLEV))

!*                 CONTRIBUTION FROM ADJACENT CLOUD

    AI5(JL,2,JK1+1,JK1) = ZCLM5(JL,JK1,JK1)
  ENDDO

!*                 CONTRIBUTION FROM OTHER CLOUDY FRACTIONS

  DO JK = KLEV-1 , JK1 , -1
    DO JL = KIDIA,KFDIA
      ZCFRAC5 = ZCLM5(JL,JK1,JK+1) - ZCLM5(JL,JK1,JK)
      AI5(JL,2,JK+2,JK1) =  ZCFRAC5
    ENDDO
  ENDDO

ENDDO



!*         3.2     UPWARD FLUX AT THE SURFACE
!                  --------------------------

DO JL = KIDIA,KFDIA
  AI5(JL,1,1,1) = _ONE_
ENDDO

!320  CONTINUE

!*         3.3     UPWARD FLUXES
!                  -------------

!330  CONTINUE

DO JK1 = 2 , KLEV+1

!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

  DO JL = KIDIA,KFDIA
    AI5(JL,1,1,JK1) = (_ONE_ - ZCLM5(JL,JK1,1))

!*                 CONTRIBUTION FROM ADJACENT CLOUD

    AI5(JL,1,JK1,JK1) =  ZCLM5(JL,JK1,JK1-1)
  ENDDO

!*                 CONTRIBUTION FROM OTHER CLOUDY FRACTIONS

  DO JK = 2 , JK1-1
    DO JL = KIDIA,KFDIA
      ZCFRAC5 = ZCLM5(JL,JK1,JK-1) - ZCLM5(JL,JK1,JK)
      AI5(JL,1,JK,JK1) = ZCFRAC5
    ENDDO
  ENDDO

ENDDO

!     ------------------------------------------------------------------

!                 ----- ADJOINT COMPUTATION ------

!     ------------------------------------------------------------------

!*                        INITIALIZATIONS
!                         ---------------

ZCLOUD(:) = _ZERO_
ZCLEAR(:) = _ZERO_
ZSUM(:)   = _ZERO_
ZEMIS(:,:)  = _ZERO_
ZCLM(:,:,:) = _ZERO_
ZCLFR(:,:)= _ZERO_

!*         3.3     UPWARD FLUXES
!                  -------------

!1330  CONTINUE

DO JK1 = KLEV+1, 2, -1

!*                 CONTRIBUTION FROM OTHER CLOUDY FRACTIONS

  DO JK = JK1-1, 2, -1
    DO JL = KIDIA,KFDIA
      ZCFRAC = _ZERO_
      
      ZCFRAC = ZCFRAC + AI (JL,1,JK,JK1)
      AI (JL,1,JK,JK1) = _ZERO_
      
      ZCLM(JL,JK1,JK-1) = ZCLM(JL,JK1,JK-1) + ZCFRAC
      ZCLM(JL,JK1,JK)   = ZCLM(JL,JK1,JK) - ZCFRAC
    ENDDO
  ENDDO

!*                 CONTRIBUTION FROM ADJACENT CLOUD

  DO JL = KIDIA,KFDIA
    ZCLM(JL,JK1,JK1-1) = ZCLM(JL,JK1,JK1-1) + AI (JL,1,JK1,JK1)
    AI (JL,1,JK1,JK1) = _ZERO_
    
!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

    ZCLM(JL,JK1,1) = ZCLM(JL,JK1,1) - AI (JL,1,1,JK1)
    AI (JL,1,1,JK1) = _ZERO_
  ENDDO

ENDDO

!*         3.      FLUXES FOR PARTIAL/MULTIPLE LAYERED CLOUDINESS
!                  ----------------------------------------------

!*         3.2     UPWARD FLUX AT THE SURFACE
!                  --------------------------

!320  CONTINUE

DO JL = KIDIA,KFDIA
  AI (JL,1,1,1) = _ZERO_
ENDDO

!*         3.1     DOWNWARD FLUXES
!                  ---------------

!310  CONTINUE

DO JK1 = 1, KLEV

!*                 CONTRIBUTION FROM OTHER CLOUDY FRACTIONS

  DO JK = JK1, KLEV-1
    DO JL = KIDIA,KFDIA
      ZCFRAC = _ZERO_
      
      ZCFRAC = ZCFRAC + AI (JL,2,JK+2,JK1)
      AI (JL,2,JK+2,JK1) = _ZERO_
      
      ZCLM(JL,JK1,JK+1) = ZCLM(JL,JK1,JK+1) + ZCFRAC
      ZCLM(JL,JK1,JK) = ZCLM(JL,JK1,JK) - ZCFRAC
    ENDDO
  ENDDO
  
!*                 CONTRIBUTION FROM ADJACENT CLOUD

  DO JL = KIDIA,KFDIA
    ZCLM(JL,JK1,JK1) = ZCLM(JL,JK1,JK1) + AI (JL,2,JK1+1,JK1)
    AI (JL,2,JK1+1,JK1) = _ZERO_

!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

    ZCLM(JL,JK1,KLEV) = ZCLM(JL,JK1,KLEV) - AI (JL,2,1,JK1)
    AI (JL,2,1,JK1) = _ZERO_
  ENDDO    
  
ENDDO
      
!300  CONTINUE

AI  = _ZERO_


!*         2.5     CLOUD COVER ABOVE THE LEVEL OF CALCULATION
!                  ------------------------------------------

!250  CONTINUE

IF (LRAISANEN) THEN
!* maximum-random (Raisanen 1998)

  DO JK1 = KLEV, 1, -1
    DO JK = KLEV, JK1+1, -1
      IKL = KLEV + 1 - JK
      DO JL = KIDIA,KFDIA

        ZTRM = _ZERO_
        ZTR1 = _ZERO_
        ZTR2 = _ZERO_
        ZCADJ = _ZERO_

        ZSUM(JL) = ZSUM(JL)+ZCLM(JL,JK1,JK)
        ZCLM(JL,JK1,JK) = _ZERO_
        ZCLOUD(JL) = ZCLOUD(JL)+ZSUM(JL)

        ZEMIS(JL,JK) = ZEMIS(JL,JK) + (ZCADJA5(JL,JK) &
         &    *(_ONE_-ZEMISA5(JL,JK-1))*ZTR15(JL,JK1,JK) &
         &    +(ZCLFR5(JL,IKL)-ZCADJA5(JL,JK))*ZTR25(JL,JK1,JK)) &
         &    *ZCLOUD(JL)
        ZTR1 = ZTR1 + ZEMISA5(JL,JK)*ZCADJA5(JL,JK) &
         &   *(_ONE_-ZEMISA5(JL,JK-1))*ZCLOUD(JL)
        ZCADJ = ZCADJ+ZEMISA5(JL,JK)*(ZTR15(JL,JK1,JK) &
         &    *(_ONE_-ZEMISA5(JL,JK-1))-ZTR25(JL,JK1,JK)) &
         &    *ZCLOUD(JL)
        ZEMIS(JL,JK-1) = ZEMIS(JL,JK-1) - ZEMISA5(JL,JK) &
         &    *ZCADJA5(JL,JK)*ZTR15(JL,JK1,JK)*ZCLOUD(JL)
        ZTR2 = ZTR2 + ZEMISA5(JL,JK) &
         &    *(ZCLFR5(JL,IKL)-ZCADJA5(JL,JK))*ZCLOUD(JL)
        ZCLFR(JL,IKL) = ZCLFR(JL,IKL) + ZEMISA5(JL,JK) &
         &    *ZTR25(JL,JK1,JK)*ZCLOUD(JL)
        ZCLOUD(JL)=_ZERO_

        IF (ZCLFR5(JL,IKL) <= ZCLFR5(JL,IKL+1)) THEN
          ZCLFR(JL,IKL) = ZCLFR(JL,IKL) + ZCADJ
        ELSE
          ZCLFR(JL,IKL+1) = ZCLFR(JL,IKL+1) + ZCADJ
        ENDIF
        ZCADJ = _ZERO_

        ZSUM(JL) = ZSUM(JL) - ZTR2/(_ONE_ - ZCLFR5(JL,IKL+1))
        ZCLOUD(JL) = ZCLOUD(JL) + ZTR2/(_ONE_ - ZCLFR5(JL,IKL+1))
        ZTR1 = ZTR1 - ZCLFR5(JL,IKL+1)*ZTR2 &
         &   / (_ONE_ - ZCLFR5(JL,IKL+1))
        ZCLFR(JL,IKL+1) = ZCLFR(JL,IKL+1) &
         &   + (_ONE_ -ZSUMA5(JL,JK1,JK-1)+ZCLOUDA5(JL,JK1,JK-1) &
         &   - ZTR15(JL,JK1,JK))*ZTR2 &
         &   / (_ONE_ - ZCLFR5(JL,IKL+1))**2
        ZTR2  = _ZERO_
        ZCLOUD(JL) = ZCLOUD(JL) + ZTR1/ZTRMA5(JL,JK)
        ZTRM = ZTRM - ZCLOUDA5(JL,JK1,JK-1)*ZTR1/ZTRMA5(JL,JK)**2
        ZTR1 = _ZERO_

        IF (PCLDLD5(JL,JK-1) > REPCLC) THEN
          PCLDLD(JL,JK-1) = PCLDLD(JL,JK-1) + ZTRM
        ENDIF
        ZTRM = _ZERO_
      ENDDO
    ENDDO

    DO JL = KIDIA,KFDIA
      ZSUM(JL) = ZSUM(JL) + ZCLM (JL,JK1,JK1)
      ZCLM (JL,JK1,JK1) = _ZERO_
      ZCLOUD(JL) = ZCLOUD(JL) + ZSUM (JL)
      ZSUM (JL) = _ZERO_
      PCLDLD(JL,JK1) = PCLDLD(JL,JK1) + ZCLOUD (JL)
      ZCLOUD (JL) = _ZERO_
    ENDDO
  ENDDO

  DO JK = KLEV, 1, -1
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      PCLDLD(JL,JK) = PCLDLD(JL,JK) + ZEMIS(JL,JK)/ZCLFR5(JL,IKL)
      ZCLFR(JL,IKL) = ZCLFR(JL,IKL) &
       &   - PCLDLD5(JL,JK)*ZEMIS(JL,JK)/(ZCLFR5(JL,IKL)**2)
      ZEMIS(JL,JK) = _ZERO_
    ENDDO
  ENDDO

  ZEMIS(:,:)  = _ZERO_

ELSE

  DO JK1 = KLEV, 1, -1
  
    DO JK = KLEV, JK1, -1
      DO JL = KIDIA,KFDIA
        ZDEN = _ZERO_
        ZNUM = _ZERO_
      
        IF (NOVLP == 1) THEN
!* maximum-random
          PCLDLD(JL,JK) = PCLDLD(JL,JK) + ZCLOUD (JL)
          ZCLOUD (JL) = _ZERO_
          ZCLEAR(JL) = ZCLEAR(JL) - ZCLM (JL,JK1,JK)
          ZCLM (JL,JK1,JK) = _ZERO_
          ZNUM = ZNUM - ZCLEAR(JL)*ZCLEARA5(JL,JK1,JK) &
           & /(_ONE_-ZDEN5(JL,JK1,JK))
          ZDEN = ZDEN + ZCLEAR(JL)*ZCLEARA5(JL,JK1,JK) &
           & *(_ONE_-ZNUM5(JL,JK1,JK))/((_ONE_-ZDEN5(JL,JK1,JK))**2)
          ZCLEAR(JL)=ZCLEAR(JL)*(_ONE_- ZNUM5(JL,JK1,JK)) &
           & /(_ONE_-ZDEN5(JL,JK1,JK))
        
          IF (ZCLOUDA5(JL,JK1,JK) <= _ONE_-REPCLC) THEN  
            ZCLOUD(JL) = ZCLOUD(JL) + ZDEN
          ENDIF
          IF (PCLDLD5(JL,JK) >= ZCLOUDA5(JL,JK1,JK)) THEN
            PCLDLD (JL,JK) = PCLDLD (JL,JK) + ZNUM
          ELSE
            ZCLOUD(JL) = ZCLOUD(JL) + ZNUM
          ENDIF

        ELSEIF (NOVLP == 2) THEN
!* maximum
          ZCLOUD(JL) = ZCLOUD(JL) + ZCLM (JL,JK1,JK)
          ZCLM (JL,JK1,JK) = _ZERO_
          IF (PCLDLD5(JL,JK) >= ZCLOUDA5(JL,JK1,JK)) THEN
            PCLDLD(JL,JK) = PCLDLD(JL,JK) + ZCLOUD (JL)
            ZCLOUD (JL) = _ZERO_
          ENDIF

        ELSEIF (NOVLP == 3) THEN
!* random
          ZCLOUD(JL) = ZCLOUD(JL) + ZCLM (JL,JK1,JK)
          ZCLM (JL,JK1,JK) = _ZERO_
          ZCLEAR(JL) = ZCLEAR(JL) - ZCLOUD (JL)
          ZCLOUD (JL) = _ZERO_
          PCLDLD(JL,JK) = PCLDLD(JL,JK) - ZCLEAR(JL) &
           & * ZCLEARA5(JL,JK1,JK)
          ZCLEAR(JL)  = ZCLEAR(JL)*(_ONE_ - PCLDLD5(JL,JK))
        ENDIF
      ENDDO
    ENDDO
  
    DO JL = KIDIA,KFDIA
      ZCLOUD(JL) =_ZERO_
      ZCLEAR(JL) =_ZERO_
    ENDDO
  ENDDO

ENDIF

!*         2.4     CLOUD COVER BELOW THE LEVEL OF CALCULATION
!                  ------------------------------------------

!240  CONTINUE

IF (LRAISANEN) THEN

!* maximum-random (Raisanen 1998)

  DO JK1 = KLEV+1, 2, -1
    DO JK = 1, JK1 - 2
      IKL = KLEV+1-JK
      DO JL = KIDIA,KFDIA

        ZTRM = _ZERO_
        ZTR1 = _ZERO_
        ZTR2 = _ZERO_
        ZCADJ = _ZERO_

        ZSUM(JL) = ZSUM(JL) + ZCLM(JL,JK1,JK)
        ZCLM(JL,JK1,JK) = _ZERO_
        ZCLOUD(JL) = ZCLOUD(JL) + ZSUM(JL)

        ZEMIS(JL,JK) = ZEMIS(JL,JK) + (ZCADJB5(JL,JK) &
         &    * (_ONE_-ZEMISB5(JL,JK+1))*ZTR15(JL,JK1,JK) &
         &    + (ZCLFR5(JL,IKL)-ZCADJB5(JL,JK)) &
         &    * ZTR25(JL,JK1,JK))*ZCLOUD(JL)
        ZTR1 = ZTR1 + ZEMISB5(JL,JK)*ZCADJB5(JL,JK) &
         &    * (_ONE_-ZEMISB5(JL,JK+1))*ZCLOUD(JL)
        ZCADJ = ZCADJ + ZEMISB5(JL,JK)*(ZTR15(JL,JK1,JK) &
         &    *(_ONE_-ZEMISB5(JL,JK+1))-ZTR25(JL,JK1,JK))*ZCLOUD(JL)
        ZEMIS(JL,JK+1) = ZEMIS(JL,JK+1) - ZEMISB5(JL,JK) &
         &    *ZCADJB5(JL,JK)*ZTR15(JL,JK1,JK)*ZCLOUD(JL)
        ZTR2 = ZTR2 + ZEMISB5(JL,JK) &
         &   * (ZCLFR5(JL,IKL)-ZCADJB5(JL,JK))*ZCLOUD(JL)
        ZCLFR(JL,IKL) = ZCLFR(JL,IKL) + ZEMISB5(JL,JK) &
         &   *ZTR25(JL,JK1,JK)*ZCLOUD(JL)
        ZCLOUD(JL) = _ZERO_

        IF (ZCLFR5(JL,IKL) <= ZCLFR5(JL,IKL-1)) THEN
          ZCLFR(JL,IKL) = ZCLFR(JL,IKL) + ZCADJ
        ELSE
          ZCLFR(JL,IKL-1) = ZCLFR(JL,IKL-1) + ZCADJ
        ENDIF
        ZCADJ = _ZERO_

        ZSUM(JL) = ZSUM(JL) - ZTR2/(_ONE_ - ZCLFR5(JL,IKL-1))
        ZCLOUD(JL) = ZCLOUD(JL) + ZTR2/(_ONE_ - ZCLFR5(JL,IKL-1))
        ZTR1 = ZTR1 - ZCLFR5(JL,IKL-1)*ZTR2/(_ONE_ - ZCLFR5(JL,IKL-1))
        ZCLFR(JL,IKL-1) = ZCLFR(JL,IKL-1) &
         &  + (_ONE_ -ZSUMB5(JL,JK1,JK+1)+ZCLOUD5(JL,JK1,JK+1) &
         &  - ZTR15(JL,JK1,JK))*ZTR2/(_ONE_ - ZCLFR5(JL,IKL-1))**2
        ZTR2 = _ZERO_

        ZCLOUD(JL) = ZCLOUD(JL) + ZTR1/ZTRMB5(JL,JK)
        ZTRM = ZTRM - ZCLOUD5(JL,JK1,JK+1)*ZTR1/ZTRMB5(JL,JK)**2
        ZTR1 = _ZERO_

        IF (PCLDLU5(JL,JK+1) > REPCLC) THEN
          PCLDLU(JL,JK+1) = PCLDLU(JL,JK+1) + ZTRM
        ENDIF
        ZTRM = _ZERO_
      ENDDO
    ENDDO

    DO JL = KIDIA,KFDIA
      ZSUM(JL) = ZSUM(JL) + ZCLM (JL,JK1,JK1-1)
      ZCLM (JL,JK1,JK1-1) = _ZERO_
      ZCLOUD(JL) = ZCLOUD(JL) + ZSUM (JL)
      ZSUM (JL) = _ZERO_
      PCLDLU(JL,JK1-1) = PCLDLU(JL,JK1-1) + ZCLOUD (JL)
      ZCLOUD (JL) = _ZERO_
    ENDDO
  ENDDO

  DO JK = KLEV, 1, -1
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      PCLDLU(JL,JK) = PCLDLU(JL,JK) + ZEMIS(JL,JK)/ZCLFR5(JL,IKL)
      ZCLFR(JL,IKL) = ZCLFR(JL,IKL) &
       &   - PCLDLU5(JL,JK)*ZEMIS(JL,JK)/(ZCLFR5(JL,IKL)**2)
      ZEMIS(JL,JK) = _ZERO_
      
      IF (ZCLFR5(JL,IKL) >= _ONE_-REPCLC) THEN
        ZCLFR (JL,IKL) = _ZERO_
      ENDIF
      IF (ZCLFR5(JL,IKL) <= REPCLC) THEN
        ZCLFR (JL,IKL) = _ZERO_
      ENDIF
      PCLFR (JL,IKL) = PCLFR (JL,IKL) + ZCLFR (JL,IKL)
      ZCLFR (JL,IKL) = _ZERO_      
    ENDDO
  ENDDO

  ZEMIS(:,:)  = _ZERO_

ELSE

  DO JK1 = KLEV+1, 2, -1

    DO JL = KIDIA,KFDIA
      ZCLEAR5(JL,JK1,JK1)= 1.
      ZCLOUD5(JL,JK1,JK1)= 0.
    ENDDO

    DO JK = 1, JK1 - 1
      DO JL = KIDIA,KFDIA
        ZDEN = _ZERO_
        ZNUM = _ZERO_
      
        IF (NOVLP == 1) THEN
!* maximum-random
          PCLDLU(JL,JK) = PCLDLU(JL,JK) + ZCLOUD (JL)
          ZCLOUD (JL) = _ZERO_
          ZCLEAR(JL) = ZCLEAR(JL) - ZCLM (JL,JK1,JK)
          ZCLM (JL,JK1,JK) = _ZERO_
          ZNUM = ZNUM - ZCLEAR(JL)*ZCLEAR5(JL,JK1,JK+1) &
           & /(_ONE_-ZDEN5(JL,JK1,JK))
          ZDEN = ZDEN + ZCLEAR(JL)*ZCLEAR5(JL,JK1,JK+1) &
           & *(_ONE_-ZNUM5(JL,JK1,JK))/((_ONE_-ZDEN5(JL,JK1,JK))**2)
          ZCLEAR(JL)=ZCLEAR(JL)*(_ONE_-ZNUM5(JL,JK1,JK)) &
           & /(_ONE_-ZDEN5(JL,JK1,JK))
       
          IF (ZCLOUD5(JL,JK1,JK+1) <= _ONE_-REPCLC) THEN
            ZCLOUD(JL) = ZCLOUD(JL) + ZDEN
          ENDIF
          IF (PCLDLU5(JL,JK) >= ZCLOUD5(JL,JK1,JK+1)) THEN
            PCLDLU (JL,JK) = PCLDLU (JL,JK) + ZNUM
          ELSE
            ZCLOUD(JL) = ZCLOUD(JL) + ZNUM
          ENDIF
        
        ELSEIF (NOVLP == 2) THEN
!* maximum
          ZCLOUD(JL) = ZCLOUD(JL) + ZCLM (JL,JK1,JK)
          ZCLM (JL,JK1,JK) = _ZERO_
          IF (PCLDLU5(JL,JK) >= ZCLOUD5(JL,JK1,JK+1)) THEN
            PCLDLU(JL,JK) =  PCLDLU(JL,JK) + ZCLOUD (JL)
            ZCLOUD (JL) = _ZERO_
          ENDIF
        
        ELSEIF (NOVLP == 3) THEN
!* random
          ZCLOUD(JL) = ZCLOUD(JL) + ZCLM (JL,JK1,JK)
          ZCLM (JL,JK1,JK) = _ZERO_
          ZCLEAR(JL) = ZCLEAR(JL) - ZCLOUD (JL)
          ZCLOUD (JL) = _ZERO_
          PCLDLU(JL,JK) = PCLDLU(JL,JK) - ZCLEAR(JL) &
           & *ZCLEAR5(JL,JK1,JK+1)
          ZCLEAR(JL)  = ZCLEAR(JL)*(_ONE_ - PCLDLU5(JL,JK))
        ENDIF
      ENDDO
    ENDDO
  
    DO JL = KIDIA,KFDIA
      ZCLOUD(JL) =_ZERO_
      ZCLEAR(JL) =_ZERO_
    ENDDO 
  ENDDO

ENDIF

!*         2.      EFFECT OF CLOUDINESS ON LONGWAVE FLUXES
!                  ---------------------------------------

!*         2.2     CLOUD COVER MATRIX
!                  ------------------

!220  CONTINUE

ZCLM (:,:,:) = _ZERO_

!     ------------------------------------------------------------------

!*         1.     INITIALIZATION
!                 --------------

!100  CONTINUE

ZCLOUD(:)  = _ZERO_
        
!-----------------------------------------------------------------------

RETURN
END SUBROUTINE LWAIAD


