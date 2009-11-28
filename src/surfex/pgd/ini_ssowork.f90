MODULE MODI_INI_SSOWORK
!
INTERFACE
!
      SUBROUTINE INI_SSOWORK(PMESHLENGTH,PDLAT,PDLON)

REAL, OPTIONAL, INTENT(IN) :: PMESHLENGTH ! average mesh length in degrees
REAL, OPTIONAL, INTENT(IN) :: PDLAT       ! input file mesh size (in latitude,  degrees)
REAL, OPTIONAL, INTENT(IN) :: PDLON       ! input file mesh size (in longitude, degrees)

END SUBROUTINE INI_SSOWORK
!
END INTERFACE
!
END MODULE MODI_INI_SSOWORK
!
!     ###############################################
      SUBROUTINE INI_SSOWORK(PMESHLENGTH,PDLAT,PDLON)
!     ###############################################
!
!!**** *INI_SSOWORK* initializes and allocate work arrays for SSO reading
!!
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
!!    Original    10/12/97
!!
!
USE MODD_PGDWORK,  ONLY : XSSQO, LSSQO, NSSO
USE MODD_SURF_PAR, ONLY : NUNDEF, XUNDEF
USE MODD_PGD_GRID, ONLY : NL
!
IMPLICIT NONE
!
!----------------------------------------------------------------------------
!
!*    0.1    Declaration of arguments
!            ------------------------
!
REAL, OPTIONAL, INTENT(IN) :: PMESHLENGTH ! average mesh length in degrees
REAL, OPTIONAL, INTENT(IN) :: PDLAT       ! input file mesh size (in latitude,  degrees)
REAL, OPTIONAL, INTENT(IN) :: PDLON       ! input file mesh size (in longitude, degrees)
!
!----------------------------------------------------------------------------
!
!
!*    1.     Adapt subgrid mesh to input file resolution
!            -------------------------------------------
!
IF (PRESENT(PMESHLENGTH) .AND. PRESENT(PDLAT) .AND. PRESENT(PDLON)) THEN
  IF (PDLAT/= XUNDEF .AND. PDLON /= XUNDEF) THEN
    NSSO = NINT( 2. * PMESHLENGTH / (PDLAT + PDLON) )
    NSSO = MAX(NSSO,3)
    NSSO = MIN(NSSO,10)
  ELSE
    NSSO = 10
  END IF
ELSE
  NSSO = 10
END IF
!
!----------------------------------------------------------------------------
!
!*    2.     Allocate subgrid arrays
!            -----------------------
!
IF (ALLOCATED(XSSQO)) DEALLOCATE(XSSQO)
IF (ALLOCATED(LSSQO)) DEALLOCATE(LSSQO)
!
ALLOCATE(XSSQO(NSSO,NSSO,NL))
ALLOCATE(LSSQO(NSSO,NSSO,NL))
XSSQO(:,:,:) = -99999.
LSSQO(:,:,:) = .FALSE.
!
!----------------------------------------------------------------------------
!
END SUBROUTINE INI_SSOWORK
