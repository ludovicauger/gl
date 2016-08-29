!     #########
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
!!    A. Mary     04/2016    Fractional SSO
!!
!
USE MODD_PGDWORK,  ONLY : XSSQO, LSSQO, NSSO, XFSSQO, NFSSQO, NFSSO, XRFSSO, &
                          NFSSOMAX
USE MODD_SURF_PAR, ONLY : NUNDEF, XUNDEF
USE MODD_PGD_GRID, ONLY : NL
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!----------------------------------------------------------------------------
!
!
!*    1.     Adapt subgrid mesh to input file resolution
!            -------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INI_SSOWORK',0,ZHOOK_HANDLE)
IF (PRESENT(PMESHLENGTH) .AND. PRESENT(PDLAT) .AND. PRESENT(PDLON)) THEN
  IF (PDLAT/= XUNDEF .AND. PDLON /= XUNDEF) THEN
    NSSO = NINT( 2. * PMESHLENGTH / (PDLAT + PDLON) )
    NSSO = MAX(NSSO,3)
    NSSO = MIN(NSSO,10)
    NFSSO = FLOOR( 2. * PMESHLENGTH / (PDLAT + PDLON) )
    NFSSO = NINT(XRFSSO * NFSSO)
    NFSSO = MAX(NFSSO,1)
    NFSSO = MIN(NFSSO,NFSSOMAX)
  ELSE
    NSSO = 10
    NFSSO = 10
  END IF
ELSE
  NSSO = 10
  NFSSO = 10
END IF
!
!----------------------------------------------------------------------------
!
!*    2.     Allocate subgrid arrays
!            -----------------------
!
IF (ALLOCATED(XSSQO)) DEALLOCATE(XSSQO)
IF (ALLOCATED(LSSQO)) DEALLOCATE(LSSQO)
IF (ALLOCATED(XFSSQO)) DEALLOCATE(XFSSQO)
IF (ALLOCATED(NFSSQO)) DEALLOCATE(NFSSQO)
!
ALLOCATE(XSSQO(NSSO,NSSO,NL))
ALLOCATE(LSSQO(NSSO,NSSO,NL))
ALLOCATE(XFSSQO(NFSSO,NFSSO,NL))
ALLOCATE(NFSSQO(NFSSO,NFSSO,NL))
XSSQO(:,:,:) = -99999.
LSSQO(:,:,:) = .FALSE.
XFSSQO(:,:,:) = 0.
NFSSQO(:,:,:) = 0
IF (LHOOK) CALL DR_HOOK('INI_SSOWORK',1,ZHOOK_HANDLE)
!
!----------------------------------------------------------------------------
!
END SUBROUTINE INI_SSOWORK
