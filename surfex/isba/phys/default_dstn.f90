!     #############################
      MODULE MODI_DEFAULT_DST_n
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_DST_n
!
!
END SUBROUTINE DEFAULT_DST_n
!
END INTERFACE
END MODULE MODI_DEFAULT_DST_n
!
!     ########################################################################
      SUBROUTINE DEFAULT_DST_n
!     ########################################################################
!
!!****  *DEFAULT_DST_n* - routine to set default values for the configuration for DST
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
USE MODD_DST_SURF,   ONLY : CEMISPARAM, CVERMOD, XFLX_MSS_FDG_FCT
IMPLICIT NONE
!
!-------------------------------------------------------------------------------
!
! Set initial values of variables. These are modified by namelist

XFLX_MSS_FDG_FCT = 12.0e-4 
CEMISPARAM='AMMA'
CVERMOD='NONE  '

!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_DST_n
