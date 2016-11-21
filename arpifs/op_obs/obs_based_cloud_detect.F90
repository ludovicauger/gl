SUBROUTINE OBS_BASED_CLOUD_DETECT( &
&    K__SENSOR,      &
&    K__NCHANS,      &
&    K__CHANID,      &
&    K__IMAGER_FLAG, &
&    P__LAT,         &
&    P__OBSBTS,      &
&    P__IMAGER_SDEV, &
&    P__T300,        &
&    P__T700,        &
&    P__CLDLEV,      &
&    K__MINLEV,      &
&    K__MAXLEV,      &
&    K__CLOUD_FLAG )


!*** *OBS_BASED_CLOUD_DETECT*
!        Reima Eresmaa   06/09/16

!    PURPOSE
!    -------
!    Flag cloud-contaminated AIRS/IASI/CrIS channels on the basis of information
!    contained in observed radiance data and collocated imager radiance data.

!**  INTERFACE
!    ---------
!**  *CALL* * OBS_BASED_CLOUD_DETECT( )* (FROM HRETR_RAD)
!    WHERE K__SENSOR       : Satellite sensor (AIRS/IASI/CrIS)
!          K__NCHANS       : Number of channels
!          K__CHANID       : Channel indices of input channels
!          K__IMAGER_FLAG  : Input cloud flag based on collocated imager data
!          P__LAT          : Observation latitude (degrees)
!          P__OBSBTS       : Observed spectrum of brightness temperature
!          P__IMAGER_SDEV  : Collocated imager radiance st.deviation
!          P__T300         : Model temperature at 300 hPa
!          P__T700         : Model temperature at 700 hPa
!          P__CLDLEV       : Channel height assignments
!          K__MINLEV       : Height separating upper/mid troposphere
!          K__MAXLEV       : Height separating mid/lower troposphere
!          K__CLOUD_FLAG   : Cloud flag by channel; 0=clear, 1=cloudy

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMCLDDET, ONLY : S__CLOUD_DETECT_SETUP

IMPLICIT NONE

!* 0.1 Global arrays
INTEGER(KIND=JPIM),INTENT(IN)  :: K__SENSOR          ! Sensor
INTEGER(KIND=JPIM),INTENT(IN)  :: K__NCHANS          ! No. of channels
INTEGER(KIND=JPIM),INTENT(IN)  :: K__CHANID(:)       ! Channel IDs
INTEGER(KIND=JPIM),INTENT(IN)  :: K__IMAGER_FLAG     ! Input imager flag
REAL(KIND=JPRB),   INTENT(IN)  :: P__LAT             ! Observation latitude
REAL(KIND=JPRB),   INTENT(IN)  :: P__OBSBTS(:)       ! Observed BT spectrum
REAL(KIND=JPRB),   INTENT(IN)  :: P__IMAGER_SDEV     ! Collocated IR radiance st. dev.
REAL(KIND=JPRB),   INTENT(IN)  :: P__T300            ! Model temperature at 300 hPa
REAL(KIND=JPRB),   INTENT(IN)  :: P__T700            ! Model temperature at 700 hPa
REAL(KIND=JPRB),   INTENT(IN)  :: P__CLDLEV(:)       ! Channel height assignments
INTEGER(KIND=JPIM),INTENT(IN)  :: K__MINLEV          ! Separator upper-to-mid troposphere
INTEGER(KIND=JPIM),INTENT(IN)  :: K__MAXLEV          ! Separator mid-to-lower troposphere
INTEGER(KIND=JPIM),INTENT(INOUT) :: K__CLOUD_FLAG(:) ! Output cloud flags

!* 0.2 local variables
INTEGER(KIND=JPIM) :: ISUP, ICHAN, ICHECK, IC1, IC2
INTEGER(KIND=JPIM) :: I__FIRST, I__LAST
INTEGER(KIND=JPIM), ALLOCATABLE :: I_COUNT(:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_SUPER(:)
LOGICAL :: LLCLOUD(3)
REAL(KIND=JPRB) :: Z__TDIFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!* 0.3 sensor-specific tuning parameters
INTEGER(KIND=JPIM)          :: I__Num_Superchannels       ! # of superchannels
INTEGER(KIND=JPIM), POINTER :: I__Super_Size(:)           ! # of channels per superchannel
INTEGER(KIND=JPIM), POINTER :: I__Super_List(:,:)         ! Superchannel lists
INTEGER(KIND=JPIM)          :: I__Num_Checks              ! # of superchannel-based checks
INTEGER(KIND=JPIM)          :: I__Num_Checks_South        ! # of checks South of 1st cut-off
INTEGER(KIND=JPIM)          :: I__Num_Checks_North        ! # of checks North of 2nd cut-off
INTEGER(KIND=JPIM), POINTER :: I__Superchannel_Pairs(:)   ! Superchannel pairs
INTEGER(KIND=JPIM), POINTER :: I__Rejection_Category(:)   ! Rejection power
INTEGER(KIND=JPIM)          :: I__Max_Allowed_Imager_Flag ! Imager flag threshold
REAL(KIND=JPRB)             :: Z__Max_Allowed_Imager_Sdev ! Scene homogeneity threshold
REAL(KIND=JPRB)             :: Z__Latitude_Dividers(2)    ! Cut-off latitudes
REAL(KIND=JPRB), POINTER    :: Z__Intercept(:)            ! Superchannel check threshold
REAL(KIND=JPRB), POINTER    :: Z__Gradient(:)             !    line parameters


IF (LHOOK) CALL DR_HOOK('OBS_BASED_CLOUD_DETECT',0,ZHOOK_HANDLE)


IF (S__CLOUD_DETECT_SETUP(K__SENSOR) % L__DO_OBS_BASED_DETECTION) THEN


! Get processing parameters
  I__NUM_SUPERCHANNELS       =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_SUPERCHANNELS
  I__SUPER_SIZE              => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__SUPER_SIZE
  I__SUPER_LIST              => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__SUPER_LIST
  I__NUM_CHECKS              =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_CHECKS
  I__NUM_CHECKS_SOUTH        =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_CHECKS_SOUTH
  I__NUM_CHECKS_NORTH        =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_CHECKS_NORTH
  I__SUPERCHANNEL_PAIRS      => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__SUPERCHANNEL_PAIRS
  I__REJECTION_CATEGORY      => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__REJECTION_CATEGORY
  I__MAX_ALLOWED_IMAGER_FLAG =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__MAX_ALLOWED_IMAGER_FLAG
  Z__MAX_ALLOWED_IMAGER_SDEV =  S__CLOUD_DETECT_SETUP(K__SENSOR) % R__MAX_ALLOWED_IMAGER_SDEV
  Z__LATITUDE_DIVIDERS(:)    =  S__CLOUD_DETECT_SETUP(K__SENSOR) % R__LATITUDE_DIVIDERS(:)
  Z__INTERCEPT               => S__CLOUD_DETECT_SETUP(K__SENSOR) % R__OB_INTERCEPT
  Z__GRADIENT                => S__CLOUD_DETECT_SETUP(K__SENSOR) % R__OB_GRADIENT


! Setup

  IF ( P__LAT < Z__LATITUDE_DIVIDERS(1) ) THEN      ! South of the first cut-off
    I__FIRST=1
    I__LAST=I__NUM_CHECKS_SOUTH
  ELSEIF ( P__LAT < Z__LATITUDE_DIVIDERS(2) ) THEN  ! South of the second cut-off
    I__FIRST=I__NUM_CHECKS_SOUTH+1
    I__LAST=I__NUM_CHECKS-I__NUM_CHECKS_NORTH
  ELSE                                              ! North of the second cut-off
    I__FIRST=I__NUM_CHECKS-I__NUM_CHECKS_NORTH+1
    I__LAST=I__NUM_CHECKS
  ENDIF


! Detection

  ALLOCATE (Z_SUPER(I__Num_Superchannels))
  ALLOCATE (I_COUNT(I__Num_Superchannels))


! Superchannel brightness temperatures

  Z_SUPER(:)=0.0
  I_COUNT(:)=0

  DO ISUP=1,I__Num_Superchannels
    DO ICHAN=1,K__NCHANS
      IF ( ANY(I__Super_List(ISUP,:)==K__CHANID(ICHAN)) ) THEN
         I_COUNT(ISUP)=I_COUNT(ISUP)+1
         Z_SUPER(ISUP)=Z_SUPER(ISUP)+P__OBSBTs(ICHAN)
      ENDIF
    ENDDO
    IF (I_COUNT(ISUP)>0) Z_SUPER(ISUP)=Z_SUPER(ISUP)/I_COUNT(ISUP)
  ENDDO


! Cloud checks
  LLCLOUD(:)=.FALSE.
  IF (K__IMAGER_FLAG>I__MAX_ALLOWED_IMAGER_FLAG) THEN
     LLCLOUD(:)=.TRUE.
  ENDIF

  IF (P__IMAGER_SDEV>Z__MAX_ALLOWED_IMAGER_SDEV) THEN
     LLCLOUD(:)=.TRUE.
  ENDIF

  Z__TDIFF = P__T300-P__T700

  DO ICHECK=I__FIRST,I__LAST
    IC1=ICHECK*2-1
    IC2=ICHECK*2
    IF ( I_COUNT(I__SUPERCHANNEL_PAIRS(IC1))>0 .AND. &
&        I_COUNT(I__SUPERCHANNEL_PAIRS(IC2))>0 .AND. &
&      ( Z_SUPER(I__SUPERCHANNEL_PAIRS(IC1)) - Z_SUPER(I__SUPERCHANNEL_PAIRS(IC2)) ) > &
&      ( Z__Intercept(ICHECK)+Z__Gradient(ICHECK)*(Z__TDIFF) ) ) THEN
      LLCLOUD(I__REJECTION_CATEGORY(ICHECK))=.TRUE.
    ENDIF
  ENDDO

  K__CLOUD_FLAG(:)=0

  IF (LLCLOUD(1)) K__CLOUD_FLAG(:)=1  ! All channels cloudy for category 1

  IF (LLCLOUD(2)) THEN
     WHERE (P__CLDLEV(:)>K__MINLEV) K__CLOUD_FLAG(:)=1 ! Mid- to lower channels
                                                       ! cloudy for category 2
  ENDIF

  IF (LLCLOUD(3)) THEN
     WHERE (P__CLDLEV(:)>K__MAXLEV) K__CLOUD_FLAG(:)=1 ! Lower to mid-channels
                                                       ! cloudy for category 3
  ENDIF

! Deallocation
  IF (ALLOCATED(Z_SUPER)) DEALLOCATE(Z_SUPER)
  IF (ALLOCATED(I_COUNT)) DEALLOCATE(I_COUNT)

  NULLIFY( I__SUPER_SIZE, I__SUPER_LIST, I__SUPERCHANNEL_PAIRS, Z__INTERCEPT, Z__GRADIENT)

ENDIF ! L__Do_Obs_Based_Detection

IF (LHOOK) CALL DR_HOOK('OBS_BASED_CLOUD_DETECT',1,ZHOOK_HANDLE)

END SUBROUTINE OBS_BASED_CLOUD_DETECT
