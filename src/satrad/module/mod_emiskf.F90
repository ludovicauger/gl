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
USE YOMTVRAD, ONLY : MXSENSOR

IMPLICIT NONE

SAVE

TYPE EMISKF_SENSOR_TYPE
  INTEGER (KIND=JPIM) :: MSENSOR          !sensor id
  INTEGER (KIND=JPIM) :: NKF              !number of Kalman Filters
  TYPE (KFGRID_TYPE),  POINTER :: KF(:)   !array of Kalman Filters
  INTEGER (KIND=JPIM), POINTER :: C2I(:)  !links channel number to the KF(:) array index
  INTEGER (KIND=JPIM), POINTER :: I2C(:)  !links KF(:) array index to the channel number
  INTEGER (KIND=JPIM) :: MAXCHAN          !highest channel number used
END TYPE


TYPE EMISKF_SENSOR_PTR_TYPE
  TYPE (EMISKF_SENSOR_TYPE), POINTER :: P
END TYPE


! ==========
! parameters
! ==========

INTEGER (KIND=JPIM), PARAMETER :: EMISKF_CFG_MAX_M = 1   !max dimension of obs space
INTEGER (KIND=JPIM), PARAMETER :: EMISKF_CFG_MAX_N = 3   !max dimension of model space

! QC flags

INTEGER (KIND=JPIM), PARAMETER :: EMISKF_QC_OK            = 0
INTEGER (KIND=JPIM), PARAMETER :: EMISKF_QC_OUTLIER       = 1
INTEGER (KIND=JPIM), PARAMETER :: EMISKF_QC_INVALID_INPUT = 2


! ================
! module variables
! ================

! configuration for atlases, set in EMISKF_INIT() routine

INTEGER (KIND=JPIM) :: EMISKF_CFG_N    (0:MXSENSOR)      !model dimensions for each sensor
INTEGER (KIND=JPIM) :: EMISKF_CFG_M    (0:MXSENSOR)      !obs.space dimension
INTEGER (KIND=JPIM) :: EMISKF_CFG_NLON (0:MXSENSOR)      !longitude resolution
INTEGER (KIND=JPIM) :: EMISKF_CFG_NLAT (0:MXSENSOR)      !latitude resolution
REAL    (KIND=JPRB) :: EMISKF_CFG_Q    (0:MXSENSOR,EMISKF_CFG_MAX_N,EMISKF_CFG_MAX_N)  !system noise
REAL    (KIND=JPRB) :: EMISKF_CFG_Q0   (0:MXSENSOR,EMISKF_CFG_MAX_N,EMISKF_CFG_MAX_N)  !system noise for coldstart
REAL    (KIND=JPRB) :: EMISKF_CFG_R    (0:MXSENSOR,EMISKF_CFG_MAX_M,EMISKF_CFG_MAX_M)  !obs.error covariance


!array of sensor objects
TYPE (EMISKF_SENSOR_PTR_TYPE) :: EMISKF(0:MXSENSOR)

!unit number for diagnostic messages
INTEGER (KIND=JPIM) :: EMISKF_PRINT_UNIT = -1

! myproc
INTEGER (KIND=JPIM) :: EMISKF_MYPROC = 1

! buffer for ODB data
REAL (KIND=8), ALLOCATABLE :: EMISKF_OBS(:,:)
INTEGER (KIND=JPIM) ::        EMISKF_OBS_NROWS
INTEGER (KIND=JPIM) ::        EMISKF_OBS_NCOLS


END MODULE
