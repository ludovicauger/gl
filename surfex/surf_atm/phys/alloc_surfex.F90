!     #############################################################
      SUBROUTINE ALLOC_SURFEX(KMODEL)
!     #############################################################
!
!!    AUTHOR
!!    ------
!!	R. El Khatib   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2010
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_BUFF_n,     ONLY : IO_BUFF_ALLOC
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
INTEGER, INTENT(IN) :: KMODEL    ! actual number of surfaces
!
!*       0.2   Declarations of local variables
!              -------------------------------

!-------------------------------------------------------------------------------
!
CALL IO_BUFF_ALLOC(KMODEL)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE ALLOC_SURFEX
