SUBROUTINE SU_AER_CLIMATOLOGY

! PURPOSE
! -------
! Load vertically integrated mass of aerosol species in the form of
! monthly averages with 3x3 degree lon-lat resolution, from CAMS
! free-running control run (experiment gbst), bias corrected with
! total aerosol optical depth CAMS-Interim reanalysis 2003-2011
! (experiment eac4).
!
! INTERFACE
! ---------
! SU_AER_CLIMATOLOGY is called from UPDTIM
!
!
! AUTHORS
! -------
! R. Hogan and A. Bozzo, ECMWF 2016-09-28
!
! MODIFICATIONS
! -------------
!
!-----------------------------------------------------------------------
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK

USE YOEAERC   , ONLY : RMACBC1, RMACBC2, &
     &                 RMACOR1, RMACOR2, &
     &                 RMACSD1, RMACSD2, RMACSD3, &
     &                 RMACSS1, RMACSS2, RMACSS3, &
     &                 RMACSU1

IMPLICIT NONE

! LOCAL ARRAYS
! ------------

LOGICAL, SAVE :: LLFIRSTCALL = .TRUE.

! Full and base names of the aerosol climatology file
CHARACTER(LEN=512) :: CL_FILE_NAME, CL_AER_CLIM_FILE
! "DATA" directory
CHARACTER(LEN=512)  :: CLDIRECTORY

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_AER_CLIMATOLOGY',0,ZHOOK_HANDLE)

IF (LLFIRSTCALL) THEN
  CL_AER_CLIM_FILE = "aerosol_cams_climatology_43R3a.nc"
  CALL GETENV("DATA",CLDIRECTORY)
  IF(CLDIRECTORY /= " ") THEN
    CL_FILE_NAME = TRIM(CLDIRECTORY) // "/ifsdata/" // CL_AER_CLIM_FILE
  ELSE
    CL_FILE_NAME = CL_AER_CLIM_FILE
  ENDIF

  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Black_Carbon_hydrophilic', RMACBC1)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Black_Carbon_hydrophobic', RMACBC2)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Organic_Matter_hydrophilic', RMACOR1)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Organic_Matter_hydrophobic', RMACOR2)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Mineral_Dust_bin1', RMACSD1)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Mineral_Dust_bin2', RMACSD2)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Mineral_Dust_bin3', RMACSD3)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Sea_Salt_bin1', RMACSS1)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Sea_Salt_bin2', RMACSS2)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Sea_Salt_bin3', RMACSS3)
  CALL LOAD_AEROSOL_SPECIES(CL_FILE_NAME, 'Sulfates', RMACSU1)

ENDIF

LLFIRSTCALL = .FALSE.

IF (LHOOK) CALL DR_HOOK('SU_AER_CLIMATOLOGY',1,ZHOOK_HANDLE)


CONTAINS

  ! Load an individual aerosol species (or receive it from the first
  ! MPI task)
  SUBROUTINE LOAD_AEROSOL_SPECIES(CD_FILE_NAME, CD_VAR_NAME, PVAR)
    USE YOMMP0    , ONLY : MYPROC, NPROC
    USE MPL_MODULE, ONLY : MPL_BROADCAST
    USE YOMTAG    , ONLY : MTAGRAD
    USE EASY_NETCDF,ONLY : NETCDF_FILE
    USE YOMLUN    , ONLY : NULERR
    USE YOMHOOK   , ONLY : LHOOK, DR_HOOK

    IMPLICIT NONE

    ! Full name of the aerosol climatology file
    CHARACTER(LEN=*), INTENT(IN) :: CD_FILE_NAME
    ! Name of the variable in the file
    CHARACTER(LEN=*), INTENT(IN) :: CD_VAR_NAME
    ! Variable to be filled
    REAL(KIND=JPRB), ALLOCATABLE, INTENT(INOUT) :: PVAR(:,:,:)

    ! Expected dimension lengths for month, latitude and longitude
    INTEGER(KIND=JPIM), PARAMETER :: IMONTH = 12
    INTEGER(KIND=JPIM), PARAMETER :: ILAT   = 61
    INTEGER(KIND=JPIM), PARAMETER :: ILON   = 120
    
    ! The NetCDF file containing the input climatology
    TYPE(NETCDF_FILE)  :: FILE

    REAL(KIND=JPRB) :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('SU_AER_CLIMATOLOGY:LOAD_AEROSOL_SPECIES',0,ZHOOK_HANDLE)

    ! First process actually loads the file
    IF (MYPROC == 1) THEN
      CALL FILE%OPEN(TRIM(CD_FILE_NAME), IVERBOSE=4)
      CALL FILE%GET(TRIM(CD_VAR_NAME), PVAR)
      CALL FILE%CLOSE()

      ! Check dimensions
      IF (SIZE(PVAR,1) /= ILON .OR. SIZE(PVAR,2) /= ILAT &
           &                   .OR. SIZE(PVAR,3) /= IMONTH) THEN
        WRITE(NULERR,*) CD_VAR_NAME, 'in', CD_FILE_NAME, 'must be dimensioned (', &
             &  ILON, ",", ILAT, ",", IMONTH, ")"
        CALL ABOR1("Error reading aerosol climatology NetCDF file")
      ENDIF
    ELSE
      ALLOCATE(PVAR(ILON, ILAT, IMONTH))
    ENDIF

    ! If there are more than one processes then broadcast the data
    ! (which means receive the data if MYPROC==1)
    IF (NPROC > 1) THEN
      CALL MPL_BROADCAST(PVAR, MTAGRAD, 1, &
           &   CDSTRING='SU_AER_CLIMATOLOGY:LOAD_AEROSOL_SPECIES')
    ENDIF

    IF (LHOOK) CALL DR_HOOK('SU_AER_CLIMATOLOGY:LOAD_AEROSOL_SPECIES',1,ZHOOK_HANDLE)

  END SUBROUTINE LOAD_AEROSOL_SPECIES

END SUBROUTINE SU_AER_CLIMATOLOGY
