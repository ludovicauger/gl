SUBROUTINE CF_DIGITAL( &
&    K__SENSOR,         &
&    K__BAND,           &
&    K__NUMCHANS,       &
&    P__DBT,            &
&    K__INDEX,          &
&    K__CHAN_HIGH,      &
&    K__CHAN_LOW,       &
&    K__CHAN_WINDOWS,   &
&    K__WINDOW_WIDTH,   &
&    K__CLOUD_FLAG,     &
&    K__CLOUD_LEVEL,    &
&    K__CLEAR_LEVEL,    &
&    K__IMAGER_FLAG)  

!*** *CLOUD_DETECT* - CLOUD FLAGGING FOR AIRS USING DIGITAL FILTER
!                     OR CHI-SQUARED METHODS

!    AUTHOR: PHIL WATTS      DATE : 02-01-21

!    PURPOSE.
!    -------
!    FLAG THE PRESENCE OR OTHERWISE OF CLOUD CONTAMINATION IN AIRS
!    CHANNELS USING A RANK-SORTED/MODEL DIFFERENCE METHOD. METHODS
!    SUPPORTED ARE DIGITAL FILTER AND CHI-SQUARED FILTER.

!**  INTERFACE.
!    ---------
!**  *CALL* * CF_DIGITAL( )* (FROM CLOUD_DETECT)
!    WHERE K__SENSOR       : Satellite sensor (AIRS/IASI/CrIS)
!          K__Band         : Band number
!          K__NumChans     : Number of channels in the band
!          P__DBT          : Input DBT signal
!          K__INDEX        : Ranking index for DBT 
!          K__Chan_High    : High channel considered for initial minimum search
!          K__Chan_Low     : Low channel considered for initial minimum search
!          K__Chan_Windows : Two channels defining longwave window
!          K__Window_Width : Window width for filter
!          K__Cloud_Flag   : Cloud flag by channel; 0=clear, 1=cloudy
!          K__Cloud_Level  : Index of the highest cloud-contaminated channel
!          K__Clear_Level  : Index of the lowest clear channel
!          K__Imager_Flag  : Input flag from collocated imager data

!**  EXTERNALS
!    ---------
!    MOVINGA

!    MODIFICATIONS
!    -------------
!    NONE
!*   -----------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Collard     03-Feb-2006 Tidy up in preparation for IASI
!        A.Collard     03-May-2006 Band size is now passed in (allows
!                                  for missing channels).
!        A.Collard     04-May-2006 The index of the first cloudy channel is now
!                                  returned to allow cross-band cloud detection
!        A.Collard     16-Feb-2007 Change to the padding to allow the bottom 
!                                  channel to be flagged as clear in a 
!                                  non-quickstart situation.
!        A.Collard     16-Feb-2007 Hopefully temporary introduction of errors
!                                  to make bit-comparible with old version.
!        A.Collard     16-Jan-2009 Gradient check on quick exit 
!                                  Start channel for cold start moved to highest
!                                  channel where BT threshold exceeded
!        R.Eresmaa     23-Sep-2010 Index of the lowest clear channel added to
!                                  the output parameters.
!        R.Eresmaa     02-Mar-2011 Don't allow change of start channel if
!                                  gradient is larger than -threshold
!        R.Eresmaa     12-Feb-2013 Allow quick exit only if collocated imager
!                                  data supports hypothesis of a clear FOV


USE PARKIND1,  ONLY : JPIM     ,JPRB
USE YOMHOOK,   ONLY : LHOOK,   DR_HOOK
USE YOMCLDDET, ONLY : S__CLOUD_DETECT_SETUP


IMPLICIT NONE

!* 0.1 Global arrays
!- subroutine arguments
INTEGER(KIND=JPIM),INTENT(IN) :: K__SENSOR              ! sensor
INTEGER(KIND=JPIM),INTENT(IN) :: K__BAND                ! Band number 
INTEGER(KIND=JPIM),INTENT(IN) :: K__NUMCHANS            ! Number of useable
                                                        ! channels in band
REAL(KIND=JPRB),   INTENT(IN) :: P__DBT(K__NUMCHANS)    ! Input ranked dBT 
                                                        ! signal 
INTEGER(KIND=JPIM),INTENT(IN) :: K__INDEX(K__NUMCHANS)  ! ranking index for dBT
INTEGER(KIND=JPIM),INTENT(IN) :: K__WINDOW_WIDTH        ! Smoothing width
INTEGER(KIND=JPIM),INTENT(IN) :: K__CHAN_HIGH           ! First channel clear 
                                                        ! of high stratospheric
                                                        ! model errors
INTEGER(KIND=JPIM),INTENT(IN) :: K__CHAN_LOW            ! Last channel clear 
                                                        ! of boundary layer
                                                        ! humidity errors
INTEGER(KIND=JPIM),INTENT(IN) :: K__CHAN_WINDOWS(2)     ! Two channels defining
                                                        ! longwave window
INTEGER(KIND=JPIM),INTENT(INOUT) :: K__CLOUD_FLAG(K__NUMCHANS) ! cloud flags
INTEGER(KIND=JPIM),INTENT(OUT)   :: K__CLOUD_LEVEL      ! Index of highest cloudy channel
INTEGER(KIND=JPIM),INTENT(OUT)   :: K__CLEAR_LEVEL      ! Index of lowest clear channel
INTEGER(KIND=JPIM),INTENT(IN)    :: K__IMAGER_FLAG      ! Input flag from imager data


! Local variables


REAL(KIND=JPRB),ALLOCATABLE :: Z__DBT_SMOOTHED(:) ! Smoothed-ranked DBT signal 
                                                  ! (extended to allow for 
                                                  ! detection algorithm).
INTEGER(KIND=JPIM) :: JCH,JMIN(1),JMAX(1)
INTEGER(KIND=JPIM) :: I__BUFFER              ! Number of buffer channels  
INTEGER(KIND=JPIM) :: I__START_CHANNEL       ! channel to start filtering 
INTEGER(KIND=JPIM) :: I__START_CHANNEL_SURF  ! 2nd channel to start filtering 
INTEGER(KIND=JPIM) :: I__MAX_CHANNEL         ! Used in Quick Exit 
INTEGER(KIND=JPIM) :: I 

LOGICAL :: LLCOLD, LL__WINDOW_GRAD_CHECK, LL__STARTCHANNELCHANGED
LOGICAL :: LL__SEARCH_FOR_CLOUD_TOP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! These carry the values in S__Cloud_Detect_Setup
INTEGER(KIND=JPIM) :: I__GRADCHKINTERVAL     ! Used in calculating the gradient

REAL(KIND=JPRB)  :: Z__BT_THRESHOLD   ! Solution contaminated threshold
REAL(KIND=JPRB)  :: Z__GRAD_THRESHOLD ! Gradient threshold at which 
                                      ! to stop filter procession
REAL(KIND=JPRB)  :: Z__WINDOW_GRAD_THRESHOLD ! Gradient threshold for window
                                      ! check
#include "movinga.intfb.h"

!=============================================================================

IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',0,ZHOOK_HANDLE)

I__GRADCHKINTERVAL = &
&    S__CLOUD_DETECT_SETUP(K__SENSOR) % N__GRADCHKINTERVAL(K__BAND)
Z__BT_THRESHOLD    = &
&    S__CLOUD_DETECT_SETUP(K__SENSOR) % R__BT_THRESHOLD(K__BAND) 
Z__GRAD_THRESHOLD =  &
&    S__CLOUD_DETECT_SETUP(K__SENSOR) % R__GRAD_THRESHOLD(K__BAND)
Z__WINDOW_GRAD_THRESHOLD = &
&    S__CLOUD_DETECT_SETUP(K__SENSOR) % R__WINDOW_GRAD_THRESHOLD(K__BAND)

K__CLOUD_FLAG(:)=1

!1. Smooth with boxcar (Moving Average) filter and pad averaged array

I__BUFFER = I__GRADCHKINTERVAL
ALLOCATE(Z__DBT_SMOOTHED(-I__BUFFER+1:K__NUMCHANS+1))

CALL MOVINGA( &
&    P__DBT(K__INDEX(:)),     &
&    K__NUMCHANS,            &
&    K__WINDOW_WIDTH,         &
&    Z__DBT_SMOOTHED(1:K__NUMCHANS) )

Z__DBT_SMOOTHED(-I__BUFFER+1:0)  = Z__DBT_SMOOTHED(1)
Z__DBT_SMOOTHED(K__NUMCHANS+1) = Z__DBT_SMOOTHED(K__NUMCHANS)

!3.  Detection

!Find channels to start filtering process.
!If clouds are found starting from I__Start_Channel, we start from
!I__Start_Channel_Surf if it is lower.
JMIN=MINLOC(Z__DBT_SMOOTHED(K__CHAN_HIGH:K__NUMCHANS))
I__START_CHANNEL_SURF = K__CHAN_HIGH+JMIN(1)-1

JMIN=MINLOC(Z__DBT_SMOOTHED(K__CHAN_HIGH:K__CHAN_LOW))
I__START_CHANNEL = K__CHAN_HIGH+JMIN(1)-1

! Look for highest channel with DBT<-BT_Threshold and move I__Start_Channel
! there if higher than current I__Start_Channel:
JCH = I__START_CHANNEL
STARTCHANLOOP : DO I=K__CHAN_HIGH,K__NUMCHANS
   IF (Z__DBT_SMOOTHED(I) < -Z__BT_THRESHOLD .OR. I == I__START_CHANNEL) THEN
      JCH = I
      EXIT STARTCHANLOOP
   ENDIF
ENDDO STARTCHANLOOP
I__START_CHANNEL = JCH

! Do the same with I__Start_Channel_Surf 
JCH = I__START_CHANNEL_SURF
STARTCHANLOOP_SURF : DO I=K__CHAN_HIGH,K__NUMCHANS
   IF (Z__DBT_SMOOTHED(I) < -Z__BT_THRESHOLD .OR. I == I__START_CHANNEL_SURF) THEN
      JCH = I
      EXIT STARTCHANLOOP_SURF
   ENDIF
ENDDO STARTCHANLOOP_SURF
I__START_CHANNEL_SURF = JCH

! Find the position of the equivalent maximum departure (for quick exit test)
JMAX=MAXLOC(Z__DBT_SMOOTHED(K__CHAN_HIGH:K__NUMCHANS))
I__MAX_CHANNEL = K__CHAN_HIGH+JMAX(1)-1

LL__WINDOW_GRAD_CHECK=.TRUE.
IF (ALL(K__CHAN_WINDOWS > 0)) LL__WINDOW_GRAD_CHECK = &
&    (ABS(Z__DBT_SMOOTHED(K__INDEX(K__CHAN_WINDOWS(1))) - &
&    Z__DBT_SMOOTHED(K__INDEX(K__CHAN_WINDOWS(2)))) &
&    < Z__WINDOW_GRAD_THRESHOLD)

LL__SEARCH_FOR_CLOUD_TOP=.TRUE.

IF (ABS(Z__DBT_SMOOTHED(I__START_CHANNEL_SURF)) < Z__BT_THRESHOLD .AND. &
&    ABS(Z__DBT_SMOOTHED(I__START_CHANNEL)) < Z__BT_THRESHOLD .AND. &
&    ABS(Z__DBT_SMOOTHED(I__MAX_CHANNEL)) < Z__BT_THRESHOLD .AND. &
&    ABS(Z__DBT_SMOOTHED(K__NUMCHANS)) < Z__BT_THRESHOLD .AND. &
&    LL__WINDOW_GRAD_CHECK .AND. &
&    K__IMAGER_FLAG==0 .AND. &
&    S__CLOUD_DETECT_SETUP(K__SENSOR) % L__DO_QUICK_EXIT) THEN
   !Quick exit
   K__CLOUD_FLAG(K__INDEX(1:K__NUMCHANS)) = 0
   K__CLOUD_LEVEL = 0               ! Special Indicator of Clear FOV
   K__CLEAR_LEVEL = 0
   LL__SEARCH_FOR_CLOUD_TOP=.FALSE.

ELSEIF (ABS(Z__DBT_SMOOTHED(I__START_CHANNEL)) < Z__BT_THRESHOLD .AND. &
     &    Z__DBT_SMOOTHED(K__NUMCHANS) > Z__BT_THRESHOLD ) THEN
   !Warm cloud start at next-to-bottom channel (allowing one channel for
   !gradient calculations).
   LLCOLD = .FALSE.
   I__START_CHANNEL = K__NUMCHANS-1
ELSEIF (Z__DBT_SMOOTHED(I__START_CHANNEL) < -Z__BT_THRESHOLD ) THEN
   LLCOLD = .TRUE.
ELSEIF (Z__DBT_SMOOTHED(I__START_CHANNEL) > Z__BT_THRESHOLD ) THEN
   LLCOLD = .FALSE.
ELSE
   LLCOLD = .TRUE.
ENDIF


IF (LL__SEARCH_FOR_CLOUD_TOP) THEN

  JCH=I__START_CHANNEL

! If I__Start_Channel and I__Start_Channel_Surf differ, check that cloud is 
! detected at I__Start_Channel.  If not, set I__Start_Channel to 
! I__Start_Channel_Surf and redo warm/cold-start tests (but no quick exit)

  IF (I__START_CHANNEL /= I__START_CHANNEL_SURF) THEN

     LL__STARTCHANNELCHANGED  = .FALSE.
     IF (LLCOLD .AND. ( (Z__DBT_SMOOTHED(JCH-1)-Z__DBT_SMOOTHED(JCH+1)) < &
&         Z__GRAD_THRESHOLD .AND. &
&         Z__DBT_SMOOTHED(JCH-I__GRADCHKINTERVAL)-Z__DBT_SMOOTHED(JCH+1) < &
&         Z__GRAD_THRESHOLD .AND. &
&         ABS(Z__DBT_SMOOTHED(JCH)) < Z__BT_THRESHOLD)) THEN
             I__START_CHANNEL = I__START_CHANNEL_SURF
             LL__STARTCHANNELCHANGED  = .TRUE.
     ENDIF

     IF (LL__STARTCHANNELCHANGED) THEN

        IF (ABS(Z__DBT_SMOOTHED(I__START_CHANNEL)) < Z__BT_THRESHOLD .AND. &
&            Z__DBT_SMOOTHED(K__NUMCHANS) > Z__BT_THRESHOLD ) THEN
           !Warm cloud start at next-to-bottom channel (allowing one channel for
           !gradient calculations).
           LLCOLD = .FALSE.
           I__START_CHANNEL = K__NUMCHANS-1
        ELSEIF (Z__DBT_SMOOTHED(I__START_CHANNEL) < -Z__BT_THRESHOLD ) THEN
           LLCOLD = .TRUE. 
        ELSEIF (Z__DBT_SMOOTHED(I__START_CHANNEL) > Z__BT_THRESHOLD ) THEN
           LLCOLD = .FALSE.
        ELSE
           LLCOLD = .TRUE.
        ENDIF
        JCH = I__START_CHANNEL

     ENDIF
  ENDIF


! 3.2a if Cold then Progress towards higher channels whilst -ve difference is 
!     decreasing  
  IF (LLCOLD) THEN

     DO WHILE (( (Z__DBT_SMOOTHED(JCH-1)-Z__DBT_SMOOTHED(JCH+1)) > &
&                 Z__GRAD_THRESHOLD .OR. &
&        (Z__DBT_SMOOTHED(JCH-I__GRADCHKINTERVAL)-Z__DBT_SMOOTHED(JCH+1)) > &
&                 Z__GRAD_THRESHOLD .OR. &
&        ABS(Z__DBT_SMOOTHED(JCH)) > Z__BT_THRESHOLD) .AND. JCH > 1 )  
        JCH = JCH-1
     ENDDO
  ELSE
! 3.2b if Warm then Progress towards higher channels whilst +ve difference is 
!     decreasing

     DO WHILE ( ((Z__DBT_SMOOTHED(JCH-1)-Z__DBT_SMOOTHED(JCH+1)) < &
&                 -1.0_JPRB*Z__GRAD_THRESHOLD .OR. &
&          (Z__DBT_SMOOTHED(JCH-I__GRADCHKINTERVAL)-Z__DBT_SMOOTHED(JCH+1)) <  &
&                 -1.0_JPRB*Z__GRAD_THRESHOLD .OR. &
&          ABS(Z__DBT_SMOOTHED(JCH)) > Z__BT_THRESHOLD) .AND. JCH > 1 )
        JCH = JCH-1 
     ENDDO
  ENDIF
  K__CLOUD_LEVEL = JCH


  IF (K__CLOUD_LEVEL /= 1) K__CLOUD_FLAG(K__INDEX(1:K__CLOUD_LEVEL-1))=0

! Output channel numbers for the highest cloud and lowest clear levels
  IF (K__CLOUD_LEVEL>1) THEN
    K__CLEAR_LEVEL=K__INDEX(K__CLOUD_LEVEL-1)
  ELSE
    K__CLEAR_LEVEL=K__INDEX(K__CLOUD_LEVEL)
  ENDIF
  K__CLOUD_LEVEL=K__INDEX(K__CLOUD_LEVEL)

ENDIF    ! Search for cloud top

IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',1,ZHOOK_HANDLE)
END SUBROUTINE CF_DIGITAL
