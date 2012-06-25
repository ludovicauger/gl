!     #######################################
      SUBROUTINE CLEAN_PREP_OUTPUT_GRID
!     #######################################
!!
!!    PURPOSE
!!    -------
!!    Computes variables used for interpolation
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson                   Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     01/2004
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_PREP, ONLY : XLAT_OUT, XLON_OUT, XX_OUT, XY_OUT,LINTERP 
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!
!------------------------------------------------------------------------------
!
DEALLOCATE(XLAT_OUT)
DEALLOCATE(XLON_OUT)
DEALLOCATE(XX_OUT  )
DEALLOCATE(XY_OUT  )
!
DEALLOCATE(LINTERP )
!-------------------------------------------------------------------------------
!
END SUBROUTINE CLEAN_PREP_OUTPUT_GRID
