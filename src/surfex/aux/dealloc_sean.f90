!     ######spl
    MODULE MODI_DEALLOC_SEA_n
!   ############################
!
INTERFACE
!
SUBROUTINE DEALLOC_SEA_n
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE DEALLOC_SEA_n
!
!
END INTERFACE
!
!
END MODULE MODI_DEALLOC_SEA_n
!     ###############################################################################
SUBROUTINE DEALLOC_SEA_n
!     ###############################################################################
!
!!****  *DEALLOC_SEA_n * - Deallocate all arrays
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
USE MODD_SURF_ATM_n, ONLY : CSEA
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
IF (CSEA=='SEAFLX') THEN
  CALL DEALLOC_SEAFLUX_n
ELSE IF (CSEA=='FLUX  ') THEN
  CALL DEALLOC_IDEAL_FLUX
END IF
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_SEA_n
