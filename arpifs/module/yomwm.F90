MODULE YOMWM

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------

!*    CHAMPS PHYSIQUE POUR LES ANIMATIONS
!*    PHYSICAL FIELDS FOR ANIMATIONS

! FTHSOR(NGPTOT)           LONG WAVES RADIATION FLUX AT THE TOP

TYPE :: TWM
REAL(KIND=JPRB),ALLOCATABLE:: FTHSOR(:)
END TYPE TWM

TYPE(TWM), POINTER :: YRWM => NULL()

!    -----------------------------------------------------------------

END MODULE YOMWM
