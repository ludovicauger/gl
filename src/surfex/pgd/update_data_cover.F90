!     ########################
      MODULE MODI_UPDATE_DATA_COVER
!     ########################
INTERFACE

      SUBROUTINE UPDATE_DATA_COVER(KYEAR)
INTEGER,             INTENT(IN)    :: KYEAR        ! new year
      END SUBROUTINE UPDATE_DATA_COVER

END INTERFACE

END MODULE MODI_UPDATE_DATA_COVER

!     #########################
      SUBROUTINE UPDATE_DATA_COVER(KYEAR)
!     #########################
!
!!**** *INI_DATA_COVER* initializes cover-field correspondance arrays
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    09/2008
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------

!
USE MODD_DATA_COVER,     ONLY : NYEAR
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,             INTENT(IN)    :: KYEAR        ! new year
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!
!*    0.3    Declaration of namelists
!            ------------------------
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_UPDATE_DATA_COVER:UPDATE_DATA_COVER',0,ZHOOK_HANDLE)
IF (KYEAR /= NYEAR) THEN
  NYEAR = KYEAR
  CALL ECOCLIMAP2_LAI
  CALL INI_DATA_PARAM
END IF
IF (LHOOK) CALL DR_HOOK('MODI_UPDATE_DATA_COVER:UPDATE_DATA_COVER',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------

END SUBROUTINE UPDATE_DATA_COVER
