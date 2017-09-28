SUBROUTINE SUFPCSFX(CLFILEPGD2,KSFXPRE_CNT)

!**** *SUFPCSFX*  - Fill Fullpos namelist to take PREP fields into account

!      CLFILEPGD2 : climatology filename

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-10-2014
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      R. El Khatib 22-mar-2016 Climatology filename in argument

USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMPREP, ONLY : YPREP_CTL
USE MODD_PREP_CTL, ONLY : PREP_CTL_COUNT

IMPLICIT NONE

#include "prep_step0.h"

CHARACTER(LEN=*),              INTENT(IN)     :: CLFILEPGD2(:)
INTEGER (KIND=JPIM), INTENT(OUT) :: KSFXPRE_CNT

INTEGER (KIND=JPIM) :: JOFF, JFLD

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('SUFPCSFX',0,ZHOOK_HANDLE)

  CALL PREP_STEP0 (YPREP_CTL, CLFILEPGD2)
  CALL PREP_CTL_COUNT (YPREP_CTL, KSFXPRE_CNT)

! YPREP_CTL will be re-used in SUAFN, so we do not deallocate it

IF (LHOOK) CALL DR_HOOK ('SUFPCSFX',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPCSFX
