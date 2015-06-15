MODULE YOMCLDDET

USE PARKIND1, ONLY  : JPIM, JPRB
USE RTTOV_CONST , ONLY  : INST_ID_AIRS, INST_ID_CRIS 

IMPLICIT NONE

SAVE

! Sets up structures to be used in processing of AIRS and IASI.

! 1st Feb 2006   Original Version    A. Collard.
! 19-Nov-2014    C. Lupu   Updates to sensors and platform lists from rttov_consts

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

   ! Imager cloud detection parameters

   LOGICAL  :: L__DO_IMAGER_CLOUD_DETECTION

   INTEGER(KIND=JPIM)          :: N__NUM_IMAGER_CHANS
   INTEGER(KIND=JPIM)          :: N__NUM_IMAGER_CLUSTERS
   INTEGER(KIND=JPIM),POINTER  :: N__IMAGER_CHANS(:)

   REAL(KIND=JPRB),POINTER     :: R__STDDEV_THRESHOLD(:)
   REAL(KIND=JPRB)             :: R__COVERAGE_THRESHOLD
   REAL(KIND=JPRB)             :: R__FG_DEPARTURE_THRESHOLD

   ! Aerosol detection parameters

   LOGICAL  :: L__DO_AEROSOLDETECTION   

   INTEGER(KIND=JPIM) :: N__NUM_AEROSOL_TESTS

   INTEGER(KIND=JPIM), POINTER :: N__NUM_AEROSOL_CHANS(:)

   INTEGER(KIND=JPIM), POINTER :: N__AEROSOL_CHANS(:,:)
   REAL(KIND=JPRB),POINTER     :: R__AEROSOL_ABSCISSAE(:,:)
   REAL(KIND=JPRB),POINTER     :: R__AEROSOL_THRESHOLD(:)
   REAL(KIND=JPRB),POINTER     :: R__AEROSOLMINNORM(:)

END TYPE CLOUD_DETECT_TYPE
    
TYPE(CLOUD_DETECT_TYPE) :: &
&             S__CLOUD_DETECT_SETUP(JP__MIN_SENSOR_INDEX:JP__MAX_SENSOR_INDEX)


END MODULE YOMCLDDET
