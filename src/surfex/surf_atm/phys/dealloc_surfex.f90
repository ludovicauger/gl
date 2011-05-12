!     #################################################################################
SUBROUTINE DEALLOC_SURFEX
!     #################################################################################
!
!!****  *DEALLOC_SURFEX * - Deallocate  the surfaces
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
!!     R. El Khatib
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2010
!!------------------------------------------------------------------
!
USE MODD_IO_BUFF_n,     ONLY : IO_BUFF_DEALLO

IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
CALL IO_BUFF_DEALLO
!
!--------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_SURFEX
