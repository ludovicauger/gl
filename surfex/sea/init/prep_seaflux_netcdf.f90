!   #########################
    MODULE MODI_PREP_SEAFLUX_NETCDF
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   #########################
!
INTERFACE
!
SUBROUTINE PREP_SEAFLUX_NETCDF(HPROGRAM,HSURF,HFILE,KLUOUT,PFIELD)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! name of file
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL, POINTER, DIMENSION(:,:) :: PFIELD    ! field to interpolate horizontally
!
END SUBROUTINE PREP_SEAFLUX_NETCDF
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_SEAFLUX_NETCDF
!     #################################################################################
SUBROUTINE PREP_SEAFLUX_NETCDF(HPROGRAM,HSURF,HFILE,KLUOUT,PFIELD)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!!****  *PREP_SEAFLUX_NETCDF* - prepares SEAFLUX fields from oceanic analyses in NETCDF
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
!!     C. Lebeaupin Brossier
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2008
!!------------------------------------------------------------------
!
USE MODE_READ_NETCDF_MERCATOR
!
!USE MODD_TYPE_DATE_SURF
!
USE MODD_PREP,       ONLY : CINGRID_TYPE
USE MODD_GRID_LATLONREGUL,  ONLY : NILENGTH
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! name of file
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL,DIMENSION(:,:), POINTER    :: PFIELD    ! field to interpolate horizontally
!
!*      0.2    declarations of local variables
!
!TYPE (DATE_TIME)                :: TZTIME_GRIB    ! current date and time
!CHARACTER(LEN=6)              :: YINMODEL ! model from which GRIB file originates
REAL, DIMENSION(:),       POINTER :: ZFIELD   ! field read
CHARACTER(LEN=28) :: YNCVAR
!
!-------------------------------------------------------------------------------------
!
!*      1.     Grid type
!              ---------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_SEAFLUX_NETCDF',0,ZHOOK_HANDLE)
CINGRID_TYPE='LATLON '
!
!*      2.     Reading of field
!              ----------------
!-----------------
SELECT CASE(HSURF)
!-----------------
!
!* 2.1 Orography
!      ---------
!
  CASE('ZS     ')
    YNCVAR='topo'
    CALL PREP_NETCDF_GRID(HFILE,YNCVAR)
    CALL READ_NETCDF_ZS_SEA(HFILE,YNCVAR,ZFIELD)
    ALLOCATE(PFIELD(NILENGTH,1))
    PFIELD(:,1) = ZFIELD(:)
    DEALLOCATE(ZFIELD)
!
!
!* 2.2 Temperature profiles
!      --------------------
!
  CASE('SST    ')
    YNCVAR='temperature'
    CALL PREP_NETCDF_GRID(HFILE,YNCVAR)
    CALL READ_NETCDF_SST(HFILE,YNCVAR,ZFIELD)
    ALLOCATE(PFIELD(NILENGTH,1))
    PFIELD(:,1) = ZFIELD(:)
    DEALLOCATE(ZFIELD)
!
END SELECT
!-------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREP_SEAFLUX_NETCDF',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_SEAFLUX_NETCDF
