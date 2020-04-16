SUBROUTINE CLOUD_DETECT( &
&    K__SENSOR,     &
&    K__NCHANS,     &
&    K__CHANID,     &
&    P__MODELBTS,   &
&    P__OBSBTS,     &
&    P__CHAN_LEVEL, &
&    K__CLOUD_FLAG, &
&    K__MINLEV,     &
&    K__MAXLEV,     &
&    K__IMAGER_FLAG,&
&    P__LSM )

!*** *CLOUD_DETECT* - Cloud flagging for AIRS/IASI using digital filter 
!                     or other METHODS

!    AUTHOR: PHIL WATTS      DATE : 02-01-21

!    PURPOSE.
!    -------
!    Flag the presence or otherwise of cloud contamination in AIRS/IASI
!    channels using a rank-sorted/model difference method. Currently 
!    on a digital filter is supported.                     

!**  INTERFACE.
!    ---------
!**  *CALL* * CLOUD_DETECT( )* (FROM RADTRCLD)
!    WHERE K__SENSOR      : Satellite sensor (AIRS/IASI/CrIS)
!          K__NCHANS      : Number of channels
!          K__CHANID      : Channel indicies of input channels
!          P__MODELBTS    : Clear brightness temperatures from Model
!          P__OBSBTS      : Potentially cloudy observations
!          P__CHAN_LEVEL  : Pressure level assignment to channel (RADTRCLD)
!          K__CLOUD_FLAG  : Cloud flag by channel; 0=clear, 1=cloudy
!          K__MINLEV      : level corresponding to the top of the initial 
!                           cloud search (200hPa)
!          K__MAXLEV      : level corresponding to the lower extent of cloud
!                           search (surface)
!          K__IMAGER_FLAG : Input cloud flag based on collocated imager data
!          P__LSM         : Land-sea mask (0.0=sea, 1.0=land)

!**  EXTERNALS
!    ---------
!    KEYSORT, CF_DIGITAL, CF_CHISQR, MOVINGA

!    MODIFICATIONS
!    -------------
!    NONE
!*   ------------------------------------------------------------------
!        M.Hamrud            01-Oct-2003 CY28 Cleaning
!        A.Collard           01-Feb-2006 Big rewrite to include IASI
!        A.Collard           03-May-2006 Allow for missing channels
!        A.Collard           04-May-2006 Allow cross-band cloud detection
!        A.Collard           15-Jan-2007 Initialise with automatic cross-band for 
!                                        all channels from band 1 for IASI.
!        R.Eresmaa           23-Sep-2010 Modify the cross-band option to be based
!                                        on the lowest clear channel rather than on
!                                        the highest cloud-contaminated one.
!        R.Eresmaa           12-Feb-2013 Add input cloud flag based on collocated
!                                        imager data
!        C. Lupu             19-Nov-2014 Updates to sensors and platform lists from 
!                                        rttov_consts
!        J. Letertre-Danczak 21-Jan-2015 change aerosol condition for IASI
!        J. Letertre-Danczak 28-Oct-2015 delete aerosol detect under cloud detection
!        R. Eresmaa          18-Aug-2016 Add trace gas detection
!        R. Eresmaa          24-Feb-2017 Set land-sensitive channels always cloudy

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMCT0,    ONLY : LECMWF
USE ECSORT_MIX,ONLY : KEYSORT
USE YOMCLDDET ,ONLY : S__CLOUD_DETECT_SETUP, &
&                     JP__DIGITAL_FILTER
USE RTTOV_CONST,ONLY : INST_ID_IASI
IMPLICIT NONE

!* 0.1 Global arrays
INTEGER(KIND=JPIM),INTENT(IN)    :: K__NCHANS ! no. of channels 
INTEGER(KIND=JPIM),INTENT(IN)    :: K__SENSOR ! sensor
INTEGER(KIND=JPIM),INTENT(IN)    :: K__MINLEV ! level corresponding to top of
                                              ! initial cloud search (200hPa) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K__MAXLEV ! level corresponding bottom 
                                              ! of cloud search (surface)
INTEGER(KIND=JPIM),INTENT(IN)    :: K__CHANID(K__NCHANS)  ! Channel IDs
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__MODELBTS(K__NCHANS)! Model clear 
                                                          ! radiance estimates
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__OBSBTS(K__NCHANS)  ! Observed radiances
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__CHAN_LEVEL(K__NCHANS) ! channel level
INTEGER(KIND=JPIM),INTENT(OUT)   :: K__CLOUD_FLAG(K__NCHANS) ! cloud flags
INTEGER(KIND=JPIM),INTENT(IN)    :: K__IMAGER_FLAG ! Input flag from imager data
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__LSM    ! Land-sea mask

!* 0.2 local variables
INTEGER(KIND=JPIM)              :: IST,ICOUNT,J,I_K,JBAND,JBAND2,ICHAN
INTEGER(KIND=JPIM),ALLOCATABLE  :: I__SUP_COUNT(:,:)
REAL(KIND=JPRB),ALLOCATABLE     :: Z__SUP_MEANOBS(:,:)
LOGICAL                         :: LL__TRACEGAS

!* 0.3 Local variables - band splitting details
INTEGER(KIND=JPIM), POINTER     :: I__BANDS(:,:)     ! Channel detection bands
INTEGER(KIND=JPIM), POINTER     :: I__BAND_SIZE(:)   ! # of chans per band
INTEGER(KIND=JPIM), POINTER     :: I__BANDTOUSE(:)   ! Cross band definitions
INTEGER(KIND=JPIM)              :: I__NUM_BANDS      ! # of bands
INTEGER(KIND=JPIM)              :: I__NUMFOUNDCHANS  ! # of useable chans
INTEGER(KIND=JPIM)              :: I__BANDNUMBER(K__NCHANS) ! Channel band indicator
INTEGER(KIND=JPIM), ALLOCATABLE :: I__INDEX(:),IDCHAN(:),I__CLOUD_FLAG(:)
INTEGER(KIND=JPIM)              :: I__WINDOWBOUNDS(2)  ! Boundary of window
INTEGER(KIND=JPIM)              :: I__WINDOW_CHANS(2)  ! Boundary of longwave window
REAL(KIND=JPRB)                 :: Z__MIDTROP_THRESHOLD   ! Channel rank separator

!* 0.31 Trace gas detection parameters
INTEGER(KIND=JPIM)          :: I__NUM_TRACE_GAS_CHECKS    ! # of trace gases
INTEGER(KIND=JPIM), POINTER :: I__NUM_TRACER_CHANNELS(:)  ! # of tracer chans
INTEGER(KIND=JPIM), POINTER :: I__TRACER_CHANNELS(:,:)    ! Lists of tracer chans
INTEGER(KIND=JPIM), POINTER :: I__NUM_CONTROL_CHANNELS(:) ! # of control chans
INTEGER(KIND=JPIM), POINTER :: I__CONTROL_CHANNELS(:,:)   ! Lists of control chans
INTEGER(KIND=JPIM), POINTER :: I__NUM_FLAGGED_CHANNELS(:) ! # of chans affected
INTEGER(KIND=JPIM), POINTER :: I__FLAGGED_CHANNELS(:,:)   ! Lists of affected chans
REAL(KIND=JPRB), POINTER    :: Z__INTERCEPT(:)            ! Trace gas check threshold 
REAL(KIND=JPRB), POINTER    :: Z__GRADIENT(:)             !    line parameters

LOGICAL  :: LL__DO_CROSSBAND

REAL(KIND=JPRB), ALLOCATABLE    :: Z__DBT(:),Z__LEVEL(:)

!* 0.4 Local variables - digital filter parameters
INTEGER(KIND=JPIM)          :: I__CHAN_HIGH  ! First high channel cloud-free a-priori
INTEGER(KIND=JPIM)          :: I__CHAN_LOW   ! Lowest channel considered
INTEGER(KIND=JPIM)          :: I__FIRSTCLOUDYCHANNEL ! Highest cloud affected channel
INTEGER(KIND=JPIM)          :: I__LASTCLEARCHANNEL ! Lowest clear channel
INTEGER(KIND=JPIM)          :: I__METHOD     ! Cloud detection method
INTEGER(KIND=JPIM), POINTER :: I__WINDOW_WIDTH(:)

REAL(KIND=JPRB) :: Z__CLOUD_LEVEL  ! Pressure level of cloud
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cf_digital.intfb.h"

IF (LHOOK) CALL DR_HOOK('CLOUD_DETECT',0,ZHOOK_HANDLE)

! Get correct processing parameters for this sensor:
I__METHOD         =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__FILTER_METHOD
I__NUM_BANDS      =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_BANDS
I__BAND_SIZE      => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__BAND_SIZE
I__BANDS          => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__BANDS
I__WINDOW_WIDTH   => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__WINDOW_WIDTH
I__BANDTOUSE      => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__BANDTOUSE
LL__DO_CROSSBAND  =  S__CLOUD_DETECT_SETUP(K__SENSOR) % L__DO_CROSSBAND
Z__MIDTROP_THRESHOLD = S__CLOUD_DETECT_SETUP(K__SENSOR) % R__MIDTROP_THRESHOLD

! Initialise
K__CLOUD_FLAG(:)=1       ! intialise ALL channels to cloudy

! If using cross-band, set up an array indicating which channels correspond 
! to which bands in K__CHANID
IF (LL__DO_CROSSBAND) THEN
   I__BANDNUMBER(:)=-1  ! Initialise     
   DO JBAND = 1, I__NUM_BANDS  
      DO I_K=1,K__NCHANS
         IF (ANY(I__BANDS(:,JBAND) == K__CHANID(I_K))) &
&              I__BANDNUMBER(I_K)=JBAND
      ENDDO
   ENDDO
ENDIF

!1 Loop over bands  
BAND_LOOP: DO JBAND = 1, I__NUM_BANDS         ! Loop over bands

  ! Don't bother doing the cloud detection if we're just going to use 
  ! the results from another band anyway:
  IF (LL__DO_CROSSBAND) THEN
     IF (.NOT.(ANY(I__BANDTOUSE(:) == JBAND))) CYCLE
  ENDIF

  ALLOCATE (Z__DBT(I__BAND_SIZE(JBAND)))
  Z__DBT(:)   = 0.0_JPRB

  ALLOCATE (Z__LEVEL(I__BAND_SIZE(JBAND)))
  Z__LEVEL(:) = REAL(K__MAXLEV)

  ALLOCATE (I__CLOUD_FLAG(I__BAND_SIZE(JBAND)))
  ALLOCATE (I__INDEX(I__BAND_SIZE(JBAND)))

  ALLOCATE (IDCHAN(I__BAND_SIZE(JBAND)))
  IDCHAN(:)   = 1

  I__WINDOWBOUNDS(:)   = &
&      S__CLOUD_DETECT_SETUP(K__SENSOR) % N__WINDOW_BOUNDS(JBAND,:)

!1.1 find channels within current band --------------------------------------
  I__NUMFOUNDCHANS = 0
  I__WINDOW_CHANS(:) = -1

  DO J=1,I__BAND_SIZE(JBAND)
    DO I_K=1,K__NCHANS
      IF (K__CHANID(I_K) == I__BANDS(J,JBAND)) THEN
        IF (P__OBSBTS(I_K) < 0. .OR. P__MODELBTS(I_K) < 0.) CYCLE
        I__NUMFOUNDCHANS = I__NUMFOUNDCHANS + 1
        IF(I__NUMFOUNDCHANS > I__BAND_SIZE(JBAND)) THEN
!DJS Temporary fix
!         write(0,*)'I__NumFoundChans too big - so reset it',I__NumFoundChans,I__Band_Size(JBAND),JBAND,K__SENSOR
          I__NUMFOUNDCHANS=I__BAND_SIZE(JBAND)
        ENDIF
        Z__DBT(I__NUMFOUNDCHANS)=P__OBSBTS(I_K)-P__MODELBTS(I_K)
        Z__LEVEL(I__NUMFOUNDCHANS)=P__CHAN_LEVEL(I_K)
        I__INDEX(I__NUMFOUNDCHANS)=I__NUMFOUNDCHANS
        IDCHAN(I__NUMFOUNDCHANS)=I_K
        IF (K__CHANID(I_K) == I__WINDOWBOUNDS(1)) &
&             I__WINDOW_CHANS(1) = I__NUMFOUNDCHANS
        IF (K__CHANID(I_K) == I__WINDOWBOUNDS(2)) &
&             I__WINDOW_CHANS(2) = I__NUMFOUNDCHANS
      ENDIF
    ENDDO
  ENDDO
  IF ( I__NUMFOUNDCHANS == 0 ) THEN
     WRITE(NULOUT,*) &
&          '**CLOUD_DETECT - WARNING: CHANNELS NOT FOUND CYCLING BAND: **', &
&          JBAND
     DEALLOCATE (Z__DBT,Z__LEVEL,I__CLOUD_FLAG,I__INDEX,IDCHAN)
     CYCLE BAND_LOOP
  ENDIF

!----------------------------------------------------------------------------
  IST=0
  ICOUNT=I__NUMFOUNDCHANS
  I__CLOUD_FLAG(:)=1

!1. Sort according to level assignment
  CALL KEYSORT(IST,Z__LEVEL,ICOUNT,INDEX=I__INDEX,INIT=.TRUE.)

!1.1 Find I__CHAN_LOW - lowest channel considered based on level assignment
  J=1
  DO WHILE (J < I__NUMFOUNDCHANS .AND. Z__LEVEL(I__INDEX(J)) < REAL(K__MAXLEV))
    J=J+1
  ENDDO

  IF (J == I__NUMFOUNDCHANS) THEN
    I__CHAN_LOW = I__NUMFOUNDCHANS-1 
  ELSE
    I__CHAN_LOW = J 
  ENDIF
  IF(I__CHAN_LOW <= 1)I__CHAN_LOW=1

!1.1a Find I__CHAN_HIGH - first high channel considered cloud free a priori  
  J=1
  DO WHILE (J < I__NUMFOUNDCHANS .AND. Z__LEVEL(I__INDEX(J)) < REAL(K__MINLEV))
    J=J+1
  ENDDO
  I__CHAN_HIGH=J

!2. Call cloud detector

  IF (I__METHOD == JP__DIGITAL_FILTER) THEN
    I__CLOUD_FLAG(:) = K__CLOUD_FLAG(IDCHAN(:))
    CALL CF_DIGITAL( &
&        K__SENSOR,                    &
&        JBAND,                        &
&        I__NUMFOUNDCHANS,             &
&        Z__DBT(1:I__NUMFOUNDCHANS),   &
&        I__INDEX(1:I__NUMFOUNDCHANS), &
&        I__CHAN_HIGH,                 &
&        I__CHAN_LOW,                  &
&        I__WINDOW_CHANS,              &
&        I__WINDOW_WIDTH(JBAND),       &
&        I__CLOUD_FLAG,                &
&        I__FIRSTCLOUDYCHANNEL,        &
&        I__LASTCLEARCHANNEL,          &
&        K__IMAGER_FLAG)  
    K__CLOUD_FLAG(IDCHAN(1:I__NUMFOUNDCHANS)) = &
&                          I__CLOUD_FLAG(1:I__NUMFOUNDCHANS)

    ! Set cloud level for cross-band:
    IF (I__FIRSTCLOUDYCHANNEL == 0) THEN   ! FOV is completely clear
       Z__CLOUD_LEVEL = 1.E20   ! Large value
    ELSE 
       Z__CLOUD_LEVEL = P__CHAN_LEVEL(IDCHAN(I__LASTCLEARCHANNEL))
    ENDIF

    ! Automatically do cross band cloud detection for all channels
    ! (whether assigned a band or not) if JBand == 1.  This can be
    ! over-ridden for the other bands.

    IF (K__SENSOR == INST_ID_IASI .AND. JBAND == 1) &
&        WHERE(P__CHAN_LEVEL(:) < Z__CLOUD_LEVEL) K__CLOUD_FLAG(:) = 0

    CROSSBAND : IF (LL__DO_CROSSBAND) THEN   
       ! Cross Band:
       ! Loop through bands applying cloud detection to those that take their 
       ! cloud detection information from the current band JBAND.
       DO JBAND2 = 1, I__NUM_BANDS
          IF (I__BANDTOUSE(JBAND2) == JBAND) THEN
             WHERE(P__CHAN_LEVEL(:) < Z__CLOUD_LEVEL .AND. &
&                    I__BANDNUMBER == JBAND2) K__CLOUD_FLAG(:) = 0
          ENDIF
       ENDDO
    ENDIF CROSSBAND

  ELSE
    ! No other methods implemented as yet
    WRITE(6,*) 'Only CF_DIGITAL (I__METHOD=1) is currently implemented'
  ENDIF
  
! Deallocate arrays
  DEALLOCATE (Z__DBT,Z__LEVEL,I__CLOUD_FLAG,I__INDEX,IDCHAN)

ENDDO BAND_LOOP                      ! Loop over band

! Nullify pointers
NULLIFY(I__BAND_SIZE, I__BANDS, I__WINDOW_WIDTH, I__BANDTOUSE)


!------------------------------------------------------------------
! Set land-surface-sensitive channels cloudy
IF (LECMWF) THEN
    IF (P__LSM>0.5_JPRB) THEN
      WHERE (P__CHAN_LEVEL(:)>Z__MIDTROP_THRESHOLD*MAXVAL(P__CHAN_LEVEL(:))) &
    &   K__CLOUD_FLAG(:)=1
    ENDIF
ENDIF

!------------------------------------------------------------------
! Trace gas detection

IF ( S__CLOUD_DETECT_SETUP(K__SENSOR) % L__DO_TRACE_GAS_DETECTION ) THEN

  LL__TRACEGAS=.FALSE.

  I__NUM_TRACE_GAS_CHECKS =  S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_TRACE_GAS_CHECKS
  I__NUM_TRACER_CHANNELS  => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_TRACER_CHANNELS
  I__TRACER_CHANNELS      => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__TRACER_CHANNELS
  I__NUM_CONTROL_CHANNELS => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_CONTROL_CHANNELS
  I__CONTROL_CHANNELS     => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__CONTROL_CHANNELS
  I__NUM_FLAGGED_CHANNELS => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_FLAGGED_CHANNELS
  I__FLAGGED_CHANNELS     => S__CLOUD_DETECT_SETUP(K__SENSOR) % N__FLAGGED_CHANNELS
  Z__INTERCEPT            => S__CLOUD_DETECT_SETUP(K__SENSOR) % R__TRACE_GAS_INTERCEPT
  Z__GRADIENT             => S__CLOUD_DETECT_SETUP(K__SENSOR) % R__TRACE_GAS_GRADIENT


! Mean observed brightness temperature in tracer and control channel groups

  ALLOCATE (I__SUP_COUNT(I__NUM_TRACE_GAS_CHECKS,2))
  ALLOCATE (Z__SUP_MEANOBS(I__NUM_TRACE_GAS_CHECKS,2))

  I__SUP_COUNT(:,:)=0_JPIM
  Z__SUP_MEANOBS(:,:)=0.0_JPRB

  DO ICHAN=1,K__NCHANS

    DO J=1,I__NUM_TRACE_GAS_CHECKS
      DO I_K=1,I__NUM_TRACER_CHANNELS(J)
        IF ( K__CHANID(ICHAN) == I__TRACER_CHANNELS(J,I_K) .AND. &
&            P__OBSBTs(ICHAN)>0.0_JPRB ) THEN
          I__SUP_COUNT(J,1)=I__SUP_COUNT(J,1)+1
          Z__SUP_MEANOBS(J,1)=Z__SUP_MEANOBS(J,1)+P__OBSBTs(ICHAN)
        ENDIF
      ENDDO
    ENDDO

    DO J=1,I__NUM_TRACE_GAS_CHECKS
      DO I_K=1,I__NUM_CONTROL_CHANNELS(J)
        IF ( K__CHANID(ICHAN) == I__CONTROL_CHANNELS(J,I_K) .AND. &
&            P__OBSBTs(ICHAN)>0.0_JPRB ) THEN
          I__SUP_COUNT(J,2)=I__SUP_COUNT(J,2)+1
          Z__SUP_MEANOBS(J,2)=Z__SUP_MEANOBS(J,2)+P__OBSBTs(ICHAN)
        ENDIF
      ENDDO
    ENDDO

  ENDDO

  WHERE (I__SUP_COUNT(:,:)>1) Z__SUP_MEANOBS(:,:) = &
&    Z__SUP_MEANOBS(:,:)/I__SUP_COUNT(:,:)


! Detection on the basis of brightness temperature difference

  DO J=1,I__NUM_TRACE_GAS_CHECKS
    IF ( ( Z__SUP_MEANOBS(J,1)-Z__SUP_MEANOBS(J,2) ) < &
&        ( Z__INTERCEPT(J) + Z__GRADIENT(J) * Z__SUP_MEANOBS(J,1) ) ) &
&        LL__TRACEGAS=.TRUE.
  ENDDO


! Flagging if necessary

  IF (LL__TRACEGAS) THEN
    DO ICHAN=1,K__NCHANS
      DO J=1,I__NUM_TRACE_GAS_CHECKS
        DO I_K=1,I__NUM_FLAGGED_CHANNELS(J)
          IF ( K__CHANID(ICHAN)==I__FLAGGED_CHANNELS(J,I_K) ) K__CLOUD_FLAG(ICHAN)=1
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ENDIF ! Trace gas detection
!------------------------------------------------------------------

IF (ALLOCATED(I__SUP_COUNT)) DEALLOCATE(I__SUP_COUNT)
IF (ALLOCATED(Z__SUP_MEANOBS)) DEALLOCATE(Z__SUP_MEANOBS)

IF (LHOOK) CALL DR_HOOK('CLOUD_DETECT',1,ZHOOK_HANDLE)

END SUBROUTINE CLOUD_DETECT
