!     ##########################
      SUBROUTINE REFRESH_PGDWORK
!     ##########################
!
!!**** *REFRESH_PGDWORK* ! refreshes arrays used in PGD work module
!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    09/2008
!!
!
USE MODD_PGDWORK,  ONLY : XSSQO, LSSQO, XSUMVAL, XSUMVAL2, XSUMCOVER, NSIZE
!
IMPLICIT NONE
!
!----------------------------------------------------------------------------
!
!*    1.     Cover array
!            -----------
!
IF (ALLOCATED(XSUMCOVER)) THEN
  XSUMCOVER=0.
END IF
!----------------------------------------------------------------------------
!
!*    2.     General arrays
!            --------------
!
IF (ALLOCATED(XSUMVAL)) THEN
  XSUMVAL=0.
END IF
IF (ALLOCATED(XSUMVAL2)) THEN
  XSUMVAL2=0.
END IF
IF (ALLOCATED(NSIZE)) THEN
  NSIZE=0
END IF
!----------------------------------------------------------------------------
!
!*    3.     Subgrid arrays
!            --------------
!
IF (ALLOCATED(LSSQO)) THEN
  XSSQO(:,:,:) = -99999.
  LSSQO(:,:,:) = .FALSE.
END IF
!
!----------------------------------------------------------------------------
!
END SUBROUTINE REFRESH_PGDWORK
