!**** *MOD_EMISKF* - KALMAN FILTER EMISSIVITY ATLAS MODULE


!     Purpose.
!     --------
!       This module together with EMISKF_* routines act as an interface
!       between IFS and Kalman Filter Grid (MOD_KFGRID module and KFGRID_*
!       routines)

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!
!     ------------------------------------------------------------------

MODULE MOD_EMISKF


USE PARKIND1, ONLY: JPIM, JPRB
USE MOD_KFGRID
USE RTTOV_CONST, ONLY : NINST

IMPLICIT NONE

SAVE

TYPE EMISKF_TYPE
  INTEGER (KIND=JPIM) :: NKF              !number of Kalman Filters
  REAL (KIND=JPRB), POINTER    :: FREQUENCY(:) ! frequencies
  TYPE (KFGRID_TYPE),  POINTER :: KF(:)   !array of Kalman Filters
  INTEGER (KIND=JPIM), POINTER :: C2I(:,:)  !links channel number to the KF(:) array index (sensor,channel)
  CHARACTER(LEN=2), POINTER    :: C2Pol(:,:) ! links channel number to the polarisation used (sensor,channel)
  INTEGER (KIND=JPIM) :: MAXCHAN          !highest channel number used
END TYPE

TYPE EMISKF_LUT_KNOWN_EMISCHANS
  INTEGER (KIND=JPIM) :: SENSOR
  INTEGER (KIND=JPIM) :: EMISCHAN
  REAL (KIND=JPRB)    :: FREQUENCY
  CHARACTER(LEN=2)    :: POLARISATION
END TYPE EMISKF_LUT_KNOWN_EMISCHANS

! ==========
! parameters
! ==========

! QC flags

INTEGER (KIND=JPIM), PARAMETER :: EMISKF_QC_OK            = 0
INTEGER (KIND=JPIM), PARAMETER :: EMISKF_QC_OUTLIER       = 1
INTEGER (KIND=JPIM), PARAMETER :: EMISKF_QC_INVALID_INPUT = 2


! ================
! module variables
! ================

! configuration for atlases, set in EMISKF_INIT() routine

INTEGER (KIND=JPIM), PARAMETER :: EMISKF_CFG_N = 5   !model dimensions for each sensor
INTEGER (KIND=JPIM), PARAMETER :: EMISKF_CFG_M = 1  !obs.space dimension
INTEGER (KIND=JPIM) :: EMISKF_CFG_NLON       !longitude resolution
INTEGER (KIND=JPIM) :: EMISKF_CFG_NLAT       !latitude resolution
INTEGER (KIND=JPIM) :: EMISKF_CFG_NOBSR      !number of relaxation observation for situation-dependent R
INTEGER (KIND=JPIM) :: EMISKF_CFG_NQSIT      !approximate number of cycles to relax qsit for
REAL    (KIND=JPRB) :: EMISKF_CFG_Q    (EMISKF_CFG_N,EMISKF_CFG_N)  !system noise
REAL    (KIND=JPRB) :: EMISKF_CFG_Q0   (EMISKF_CFG_N,EMISKF_CFG_N)  !system noise for coldstart
REAL    (KIND=JPRB) :: EMISKF_CFG_R    (EMISKF_CFG_M,EMISKF_CFG_M)  !obs.error covariance
REAL    (KIND=JPRB) :: EMISKF_CFG_DEFAULT_EMIS ! default climatological emissivity

! Look-up table of known emissivity channels
TYPE (EMISKF_LUT_KNOWN_EMISCHANS), ALLOCATABLE :: LUT_EMISCHAN(:)

!array of sensor objects
TYPE (EMISKF_TYPE) :: EMISKF

!unit number for diagnostic messages
INTEGER (KIND=JPIM) :: EMISKF_PRINT_UNIT = -1

! myproc
INTEGER (KIND=JPIM) :: EMISKF_MYPROC = 1

! buffer for ODB data
REAL (KIND=JPRB), ALLOCATABLE :: EMISKF_OBS(:,:)
INTEGER (KIND=JPIM) ::        EMISKF_OBS_NROWS
INTEGER (KIND=JPIM) ::        EMISKF_OBS_NCOLS
INTEGER (KIND=JPIM), PARAMETER :: IOBS_SATID = 1
INTEGER (KIND=JPIM), PARAMETER :: IOBS_CHAN  = 2
INTEGER (KIND=JPIM), PARAMETER :: IOBS_LON   = 5
INTEGER (KIND=JPIM), PARAMETER :: IOBS_LAT   = 6
INTEGER (KIND=JPIM), PARAMETER :: IOBS_FOV   = 7
INTEGER (KIND=JPIM), PARAMETER :: IOBS_EMIS  = 8
INTEGER (KIND=JPIM), PARAMETER :: IOBS_ZENITH = 9
INTEGER (KIND=JPIM), PARAMETER :: IOBS_SENSOR = 11



END MODULE
