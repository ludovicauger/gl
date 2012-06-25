!     ######spl
    MODULE MODI_DEALLOC_TOWN_n
!   ############################
!
INTERFACE
!
SUBROUTINE DEALLOC_TOWN_n
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE DEALLOC_TOWN_n
!
!
END INTERFACE
!
!
END MODULE MODI_DEALLOC_TOWN_n
!     ###############################################################################
SUBROUTINE DEALLOC_TOWN_n
!     ###############################################################################
!
!!****  *DEALLOC_TOWN_n * - Deallocate all arrays
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!------------------------------------------------------------------
!

!
USE MODD_SURF_ATM_n, ONLY : CTOWN
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
IF (CTOWN=='TEB   ') THEN
  CALL DEALLOC_TEB_n
ELSE IF (CTOWN=='FLUX  ') THEN
  CALL DEALLOC_IDEAL_FLUX
END IF
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_TOWN_n
