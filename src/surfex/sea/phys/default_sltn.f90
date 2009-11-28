!     #############################
      MODULE MODI_DEFAULT_SLT_n
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_SLT_n
!
!
END SUBROUTINE DEFAULT_SLT_n
!
END INTERFACE
END MODULE MODI_DEFAULT_SLT_n
!
!     ########################################################################
      SUBROUTINE DEFAULT_SLT_n
!     ########################################################################
!
!!****  *DEFAULT_SLT_n* - routine to set default values for the configuration for SLT
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	Alf Grini CNRM
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    03/2005 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_SLT_SURF,   ONLY : CEMISPARAM_SLT
IMPLICIT NONE
!
!-------------------------------------------------------------------------------
!
! Set initial values of variables. These are modified by namelist
CEMISPARAM_SLT='Vig01'
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_SLT_n
