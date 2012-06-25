!     #################################################################################
SUBROUTINE DEALLOC_IDEAL_FLUX
!     #################################################################################
!
!!****  *DEALLOC_IDEAL_FLUX * - Deallocate all arrays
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
USE MODD_IDEAL_FLUX, ONLY : XSFTH, XSFTQ, XSFTS, XSFCO2, XUSTAR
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
IF (ALLOCATED(XSFTH))  DEALLOCATE(XSFTH)
IF (ALLOCATED(XSFTQ))  DEALLOCATE(XSFTQ)
IF (ALLOCATED(XSFTS))  DEALLOCATE(XSFTS)
IF (ALLOCATED(XSFCO2)) DEALLOCATE(XSFCO2)
IF (ALLOCATED(XUSTAR)) DEALLOCATE(XUSTAR)
!
!--------------------------------------------------------------------------------------
!
END SUBROUTINE DEALLOC_IDEAL_FLUX


