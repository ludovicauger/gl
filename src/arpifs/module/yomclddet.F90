MODULE YOMCLDDET

USE PARKIND1, ONLY  : JPIM, JPRB
USE RTTOV_CONST , ONLY  : INST_ID_AIRS, INST_ID_CRIS 

IMPLICIT NONE

SAVE

! Sets up structures to be used in processing of AIRS and IASI.

! 1st Feb 2006   Original Version    A. Collard.
! 19-Nov-2014    C. Lupu      Updates to sensors and platform lists from rttov_consts
! 07-Sep-2016    R. Eresmaa   Add trace-gas detection and observation-based cloud detection
! 24-Feb-2017    R. Eresmaa   Add the mid-tropospheric channel rank separator

INTEGER(KIND=JPIM), PARAMETER :: JP__DIGITAL_FILTER = 1

INTEGER(KIND=JPIM), PARAMETER :: JP__MIN_SENSOR_INDEX = INST_ID_AIRS
INTEGER(KIND=JPIM), PARAMETER :: JP__MAX_SENSOR_INDEX = INST_ID_CRIS

TYPE CLOUD_DETECT_TYPE
   INTEGER(KIND=JPIM)          :: M__SENSOR        ! Unique ID for sensor
   INTEGER(KIND=JPIM)          :: N__FILTER_METHOD ! Averaging filter for 
                                                   ! cloud detection
   INTEGER(KIND=JPIM)          :: N__NUM_BANDS     ! Number of cloud detection
                                                   ! bands
   INTEGER(KIND=JPIM),POINTER  :: N__GRADCHKINTERVAL(:) ! Window used in 
                                                   ! gradient calculation
   INTEGER(KIND=JPIM),POINTER  :: N__BAND_SIZE(:)  ! No. of chans in each band
   INTEGER(KIND=JPIM),POINTER  :: N__BANDS(:,:)    ! List of chans in bands
   INTEGER(KIND=JPIM),POINTER  :: N__WINDOW_WIDTH(:) ! List of filter window 
                                                     ! widths per band
   INTEGER(KIND=JPIM),POINTER  :: N__WINDOW_BOUNDS(:,:) ! Channels to use for 
                                          ! quick exit spectral gradient check
   INTEGER(KIND=JPIM),POINTER  :: N__BANDTOUSE(:)    ! Which band to use for cloud 
                                                     ! height (used in cross-band)

   LOGICAL  :: L__DO_QUICK_EXIT       ! Allow quick exit
   LOGICAL  :: L__DO_CROSSBAND        ! Cross band cloud detection

   ! N.B. The next two could be extended to band arrays 
   REAL(KIND=JPRB),POINTER  :: R__BT_THRESHOLD(:)   ! BT threshold for 
                                                    ! cloud  contamination
   REAL(KIND=JPRB),POINTER  :: R__GRAD_THRESHOLD(:) ! Gradient threshold for 
                                                    ! cloud contamination
   REAL(KIND=JPRB),POINTER  :: R__WINDOW_GRAD_THRESHOLD(:) ! Window gradient 
                                             ! threshold for quick exit test 
   REAL(KIND=JPRB)          :: R__MIDTROP_THRESHOLD ! Vertical rank separator for
                                             ! upper-/lower-tropospheric channels

   ! Imager cloud detection parameters

   LOGICAL  :: L__DO_IMAGER_CLOUD_DETECTION

   INTEGER(KIND=JPIM)          :: N__NUM_IMAGER_CHANS
   INTEGER(KIND=JPIM)          :: N__NUM_IMAGER_CLUSTERS
   INTEGER(KIND=JPIM),POINTER  :: N__IMAGER_CHANS(:)

   REAL(KIND=JPRB),POINTER     :: R__STDDEV_THRESHOLD(:)
   REAL(KIND=JPRB)             :: R__COVERAGE_THRESHOLD
   REAL(KIND=JPRB)             :: R__FG_DEPARTURE_THRESHOLD

   ! Trace gas detection parameters

   LOGICAL                     :: L__DO_TRACE_GAS_DETECTION  ! Allow trace gas detection

   INTEGER(KIND=JPIM)          :: N__NUM_TRACE_GAS_CHECKS    ! No. of trace gases to be checked
   INTEGER(KIND=JPIM),POINTER  :: N__NUM_TRACER_CHANNELS(:)  ! No. of gas-sensitive channels
   INTEGER(KIND=JPIM),POINTER  :: N__TRACER_CHANNELS(:,:)    ! List of gas-sensitive channels
   INTEGER(KIND=JPIM),POINTER  :: N__NUM_CONTROL_CHANNELS(:) ! No. of control channels
   INTEGER(KIND=JPIM),POINTER  :: N__CONTROL_CHANNELS(:,:)   ! List of control channels
   INTEGER(KIND=JPIM),POINTER  :: N__NUM_FLAGGED_CHANNELS(:) ! No. of affected channels
   INTEGER(KIND=JPIM),POINTER  :: N__FLAGGED_CHANNELS(:,:)   ! List of affected channels

   REAL(KIND=JPRB),POINTER     :: R__TRACE_GAS_INTERCEPT(:)  ! Threshold line parameters for
   REAL(KIND=JPRB),POINTER     :: R__TRACE_GAS_GRADIENT(:)   !    each trace gas check

   ! Observation-based cloud detection parameters

   LOGICAL  :: L__DO_OBS_BASED_DETECTION                     ! Allow obs-based detection

   INTEGER(KIND=JPIM)          :: N__NUM_SUPERCHANNELS       ! No. of superchannels
   INTEGER(KIND=JPIM),POINTER  :: N__SUPER_SIZE(:)           ! No. of chans in each superchan 
   INTEGER(KIND=JPIM),POINTER  :: N__SUPER_LIST(:,:)         ! List of chans in each superchan
   INTEGER(KIND=JPIM)          :: N__NUM_CHECKS              ! No. of cloud checks
   INTEGER(KIND=JPIM)          :: N__NUM_CHECKS_SOUTH        ! No. of checks used in the South
   INTEGER(KIND=JPIM)          :: N__NUM_CHECKS_NORTH        ! No. of checks used in the North
   INTEGER(KIND=JPIM),POINTER  :: N__SUPERCHANNEL_PAIRS(:)   ! Superchannels involved in checks
   INTEGER(KIND=JPIM),POINTER  :: N__REJECTION_CATEGORY(:)   ! Rejection power for each check
   INTEGER(KIND=JPIM)          :: N__MAX_ALLOWED_IMAGER_FLAG ! Imager cloud flag threshold

   REAL(KIND=JPRB)             :: R__MAX_ALLOWED_IMAGER_SDEV ! Imager homogeneity threshold
   REAL(KIND=JPRB)             :: R__LATITUDE_DIVIDERS(2)    ! Latitude divider
   REAL(KIND=JPRB),POINTER     :: R__OB_INTERCEPT(:)         ! Threshold line parameters for
   REAL(KIND=JPRB),POINTER     :: R__OB_GRADIENT(:)          !    each cloud check

END TYPE CLOUD_DETECT_TYPE
    
TYPE(CLOUD_DETECT_TYPE) :: &
&             S__CLOUD_DETECT_SETUP(JP__MIN_SENSOR_INDEX:JP__MAX_SENSOR_INDEX)


END MODULE YOMCLDDET
