!     #############################
      MODULE MODI_DEFAULT_AGRI
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_AGRI(OAGRIP)
!
!
LOGICAL,           INTENT(OUT) :: OAGRIP

END SUBROUTINE DEFAULT_AGRI
!
END INTERFACE

END MODULE MODI_DEFAULT_AGRI      
!     ########################################################################
      SUBROUTINE DEFAULT_AGRI(OAGRIP)
!     ########################################################################
!
!!****  *DEFAULT_ISBA* - routine to set default values for 
!                        main logical switch for irrigation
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
!!	L. Jarlan  *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2005
!!      Modified by P. Le Moigne (06/2006): seeding and irrigation
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
LOGICAL, INTENT(OUT) :: OAGRIP
!
!*       0.1   Declarations of arguments
!-------------------------------------------------------------------------------
!
! General switch
!
OAGRIP = .FALSE.
!
END SUBROUTINE DEFAULT_AGRI
