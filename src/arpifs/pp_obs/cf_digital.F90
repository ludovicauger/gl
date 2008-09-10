SUBROUTINE CF_DIGITAL( &
&    K__Sensor,         &
&    K__Band,           &
&    K__NumChans,       &
&    P__DBT,            &
&    K__INDEX,          &
&    K__Chan_High,      &
&    K__Window_Width,   &
&    K__Cloud_Flag,     &
&    K__Cloud_Level)  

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
!    WHERE K__SENSOR     : Satellite sensor (AIRS/IASI/CrIS)
!          K__Band       : Band number
!          P__DBT        : Input DBT signal
!          K__INDEX      : Ranking index for DBT 
!          K__Chan_High  : High channel considered for initial minimum search
!          K__Window_Width   : Window width for filter
!          K__Cloud_Flag     : Cloud flag by channel; 0=clear, 1=cloudy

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
 
USE PARKIND1,  ONLY : JPIM     ,JPRB
USE YOMHOOK,   ONLY : LHOOK,   DR_HOOK

USE YOMIASI, ONLY : S__Cloud_Detect_Setup

IMPLICIT NONE

!* 0.1 Global arrays
!- subroutine arguments
INTEGER(KIND=JPIM),INTENT(IN) :: K__SENSOR              ! sensor
INTEGER(KIND=JPIM),INTENT(IN) :: K__Band                ! Band number 
INTEGER(KIND=JPIM),INTENT(IN) :: K__NumChans            ! Number of useable
                                                        ! channels in band
REAL(KIND=JPRB),   INTENT(IN) :: P__DBT(K__NumChans)    ! Input ranked dBT 
                                                        ! signal 
INTEGER(KIND=JPIM),INTENT(IN) :: K__INDEX(K__NumChans)  ! ranking index for dBT
INTEGER(KIND=JPIM),INTENT(IN) :: K__Window_Width        ! Smoothing width
INTEGER(KIND=JPIM),INTENT(IN) :: K__Chan_High           ! First channel clear 
                                                        ! of high stratospheric
                                                        ! model errors
INTEGER(KIND=JPIM),INTENT(INOUT) :: K__Cloud_Flag(K__NumChans) ! cloud flags
INTEGER(KIND=JPIM),INTENT(OUT)   :: K__Cloud_Level      ! Index of first cloudy channel


! Local variables


REAL(KIND=JPRB),ALLOCATABLE :: Z__DBT_Smoothed(:) ! Smoothed-ranked DBT signal 
                                                  ! (extended to allow for 
                                                  ! detection algorithm).
INTEGER(KIND=JPIM) :: JCH,JMIN(1)
INTEGER(KIND=JPIM) :: I__Buffer            ! Number of buffer channels  
INTEGER(KIND=JPIM) :: I__Start_Channel     ! channel to start filtering 

LOGICAL :: LLCOLD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! These carry the values in S__Cloud_Detect_Setup
INTEGER(KIND=JPIM) :: I__GradChkInterval     ! Used in calculating the gradient

REAL(KIND=JPRB)  :: Z__BT_Threshold   ! Solution contaminated threshold
REAL(KIND=JPRB)  :: Z__Grad_Threshold ! Gradient threshold at which 
                                      ! to stop filter procession

#include "movinga.intfb.h"

!=============================================================================

IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',0,ZHOOK_HANDLE)

I__GradChkInterval = &
&    S__Cloud_Detect_Setup(K__SENSOR) % N__GradChkInterval(K__Band)
Z__BT_Threshold    = &
&    S__Cloud_Detect_Setup(K__SENSOR) % R__BT_Threshold(K__Band) 
Z__Grad_Threshold =  &
&    S__Cloud_Detect_Setup(K__SENSOR) % R__Grad_Threshold(K__Band)

K__Cloud_Flag(:)=1

!1. Smooth with boxcar (Moving Average) filter and pad averaged array

I__BUFFER = I__GradChkInterval
ALLOCATE(Z__DBT_Smoothed(-I__Buffer+1:K__NumChans+1))

CALL MOVINGA( &
&    P__DBT(K__INDEX(:)),     &
&    K__NumChans,            &
&    K__Window_Width,         &
&    Z__DBT_Smoothed(1:K__NumChans) )

Z__DBT_Smoothed(-I__BUFFER+1:0)  = Z__DBT_Smoothed(1)
Z__DBT_Smoothed(K__NumChans+1) = Z__DBT_Smoothed(K__NumChans)

!3.  Detection

!Find KCHAN_START - channel to start filtering process
!(Note we always start at least one channel from the end
! to allow gradient calculations).
JMIN=MINLOC(Z__DBT_Smoothed(K__Chan_High:K__NumChans))
I__Start_Channel = K__Chan_High+JMIN(1)-1
! BIT COMPATIBILITY FUDGE !!!!!!!:
I__Start_Channel = MIN(I__Start_Channel, K__NumChans-1)

IF (ABS(Z__DBT_Smoothed(I__Start_Channel)) < Z__BT_Threshold .AND. &
&    Z__DBT_Smoothed(K__NumChans) < Z__BT_Threshold .AND. &
&    S__Cloud_Detect_Setup(K__SENSOR) % L__Do_Quick_Exit) THEN
  !Quick exit
  K__Cloud_Flag(K__INDEX(1:K__NumChans)) = 0
  K__CLoud_Level = 0               ! Special Indicator of Clear FOV
  IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',1,ZHOOK_HANDLE)
  RETURN

ELSEIF (ABS(Z__DBT_Smoothed(I__Start_Channel)) < Z__BT_Threshold .AND. &
&    Z__DBT_Smoothed(K__NumChans) > Z__BT_Threshold ) THEN
   !Warm cloud start at next-to-bottom channel (allowing one channel for 
   !gradient calculations).
   LLCOLD = .FALSE.
   I__Start_Channel = K__NumChans-1
ELSEIF (Z__DBT_Smoothed(I__Start_Channel) < -Z__BT_Threshold ) THEN
  LLCOLD = .TRUE. 
ELSEIF (Z__DBT_Smoothed(I__Start_Channel) > Z__BT_Threshold ) THEN
  LLCOLD = .FALSE.
ELSE
  LLCOLD = .TRUE.
ENDIF

JCH=I__Start_Channel

! 3.2a if Cold then Progress towards higher channels whilst -ve difference is 
!     decreasing  
IF (LLCOLD) THEN
   DO WHILE (( (Z__DBT_Smoothed(JCH-1)-Z__DBT_Smoothed(JCH+1)) > &
&               Z__Grad_Threshold .OR. &
&      (Z__DBT_Smoothed(JCH-I__GradChkInterval)-Z__DBT_Smoothed(JCH+1)) > &
&               Z__Grad_Threshold .OR. &
&      ABS(Z__DBT_Smoothed(JCH)) > Z__BT_Threshold) .AND. JCH > 1 )  
      JCH = JCH-1
   ENDDO
ELSE
! 3.2b if Warm then Progress towards higher channels whilst +ve difference is 
!     decreasing
 
   DO WHILE ( ((Z__DBT_Smoothed(JCH-1)-Z__DBT_Smoothed(JCH+1)) < &
&               -1.0_JPRB*Z__Grad_Threshold .OR. &
&        (Z__DBT_Smoothed(JCH-I__GradChkInterval)-Z__DBT_Smoothed(JCH+1)) <  &
&               -1.0_JPRB*Z__Grad_Threshold .OR. &
&        ABS(Z__DBT_Smoothed(JCH)) > Z__BT_Threshold) .AND. JCH > 1 )
      JCH = JCH-1 
   ENDDO
ENDIF
K__Cloud_Level = JCH

!3.4 Check final position is not at higher level than chan_high
! check removed for PSCs and TSCs ...
!          IF (K__Cloud_Level < K__Chan_High) K__Cloud_Level=K__Chan_High

!3.3 Check departure at final position is not outside threshold
IF (ABS(Z__DBT_Smoothed(JCH)) > Z__BT_Threshold) K__Cloud_Level=1 !K__Chan_High

!   K__Cloud_Flag(K__INDEX(K__Cloud_Level:K__NumChans))=1
IF (K__Cloud_Level /= 1) K__Cloud_Flag(K__INDEX(1:K__Cloud_Level-1))=0

! Output channel number for first cloudy level
K__Cloud_Level=K__INDEX(K__Cloud_Level)

IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',1,ZHOOK_HANDLE)
END SUBROUTINE CF_DIGITAL
