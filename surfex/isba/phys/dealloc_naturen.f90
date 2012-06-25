!     ######spl
    MODULE MODI_DEALLOC_NATURE_n
!   ############################
!
INTERFACE
!
SUBROUTINE DEALLOC_NATURE_n
!
!*      0.1    declarations of arguments
!
!
END SUBROUTINE DEALLOC_NATURE_n
!
!
END INTERFACE
!
!
END MODULE MODI_DEALLOC_NATURE_n
!     ###############################################################################
SUBROUTINE DEALLOC_NATURE_n
!     ###############################################################################
!
!!****  *DEALLOC_NATURE_n * - Deallocate all arrays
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
USE MODD_SURF_ATM_n, ONLY : CNATURE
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
IF (CNATURE=='ISBA  ' .OR. CNATURE=='TSZ0  ') THEN
  CALL DEALLOC_ISBA_n
ELSE IF (CNATURE=='FLUX  ') THEN
  CALL DEALLOC_IDEAL_FLUX
END IF
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_NATURE_n
