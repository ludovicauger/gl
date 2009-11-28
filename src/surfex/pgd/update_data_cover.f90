!     ########################
      MODULE MODI_UPDATE_DATA_COVER
!     ########################
INTERFACE

      SUBROUTINE UPDATE_DATA_COVER(HPROGRAM,KYEAR)

CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
INTEGER,             INTENT(IN)    :: KYEAR        ! new year
      END SUBROUTINE UPDATE_DATA_COVER

END INTERFACE

END MODULE MODI_UPDATE_DATA_COVER

!     #########################
      SUBROUTINE UPDATE_DATA_COVER(HPROGRAM,KYEAR)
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
USE MODD_DATA_COVER,     ONLY : NYEAR, XDATA_LAI
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
INTEGER,             INTENT(IN)    :: KYEAR        ! new year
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
IF (KYEAR /= NYEAR) THEN
  NYEAR = KYEAR
  CALL ECOCLIMAP2_LAI
  CALL INI_DATA_PARAM
END IF
!-------------------------------------------------------------------------------

END SUBROUTINE UPDATE_DATA_COVER
