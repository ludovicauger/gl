SUBROUTINE CF_DIGITAL(KNCH,PDBT,KINDEX,KCHAN_HIGH,KCHAN_LOW,PTHRESH_DT,&
 & PTHRESH_GRAD,KWINDOW,KCLOUDF)  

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
!    WHERE KNCH        : Number of channels
!          PDBT        : Input DBT signal
!          KINDEX      : Ranking index for DBT 
!          KCHAN_HIGH  : Highest channel considered for initial minimum search
!          KCHAN_LOW   : Lowest channel considered
!          PTHRESH_DT  : Solution contaminated threshold
!          PTHRESH_GRAD: Gradient threshold
!          KWINDOW     : Window width for filter
!          KCLOUDF     : Cloud flag by channel; 0=clear, 1=cloudy

!**  EXTERNALS
!    ---------
!    MOVINGA

!    MODIFICATIONS
!    -------------
!    NONE
!*   -----------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!* 0.1 Global arrays
!- parameters
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCH! no. of channels 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDBT(KNCH) ! Input ranked DBT signal 
INTEGER(KIND=JPIM),INTENT(IN)    :: KINDEX(KNCH) ! ranking index for DBT
INTEGER(KIND=JPIM),INTENT(IN)    :: KCHAN_HIGH ! First channel clear of high stratospheric model errors'
INTEGER(KIND=JPIM)               :: KCHAN_LOW ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTHRESH_DT ! Solution contaminated threshold
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTHRESH_GRAD ! Gradient threshold at which to stop filter procession
INTEGER(KIND=JPIM),INTENT(IN)    :: KWINDOW ! Window width for smoothing filter
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCLOUDF(KNCH) ! cloud flags
REAL(KIND=JPRB) :: ZDBTA(KNCH+5)                  ! Smoothed-ranked DBT signal (extended to
                                      ! allow for detection algorithm).
INTEGER(KIND=JPIM) :: JCH,ICLLEV,JMIN(1)
INTEGER(KIND=JPIM) :: I_KCHAN_START     ! channel to start filtering 
LOGICAL :: LLCOLD=.TRUE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "movinga.intfb.h"
!WRITE(6,*) 'CF_DIGITAL: Sorted dBTs-'
!WRITE(6,10) PDBT(KINDEX)

!1. Smooth with boxcar (Moving Average) filter and pad averaged array
IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',0,ZHOOK_HANDLE)
CALL MOVINGA(PDBT(KINDEX),KNCH,KWINDOW,ZDBTA(6:KNCH+5))
ZDBTA(1:5)=ZDBTA(6)
 
!WRITE(6,*) 'CF_DIGITAL: Sorted/averaged dBTs-'
!WRITE(6,10) ZDBTA(6:KNCH+5) 

!3.  Detection

!Find KCHAN_START - channel to start filtering process
JMIN=MINLOC(ZDBTA(KCHAN_HIGH+5:KNCH+5))
I_KCHAN_START=KCHAN_HIGH+5+JMIN(1)-1
I_KCHAN_START=MIN(I_KCHAN_START,KNCH+4) !to allow grad check at bounds

IF (ABS(ZDBTA(I_KCHAN_START)) < PTHRESH_DT .AND. ZDBTA(KNCH+5) < PTHRESH_DT ) THEN
  !Quick exit
  KCLOUDF(KINDEX(1:KNCH))=0
  IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',1,ZHOOK_HANDLE)
  RETURN

ELSEIF (ABS(ZDBTA(I_KCHAN_START)) < PTHRESH_DT .AND. ZDBTA(KNCH+5) > PTHRESH_DT ) THEN
  !Warm cloud start at bottom channel
  LLCOLD=.FALSE.
  I_KCHAN_START=KNCH+4

ELSEIF (ZDBTA(I_KCHAN_START) < -1.0_JPRB * PTHRESH_DT) THEN
  !Cold cloud start at min KCHAN_START 
  LLCOLD=.TRUE.
  
ELSEIF (ZDBTA(I_KCHAN_START) > PTHRESH_DT ) THEN
  !Warm cloud start at KSTART
  LLCOLD=.FALSE.
ENDIF

JCH=I_KCHAN_START
 
!3.2 if Cold then Progress towards higher channels whilst -ve difference is decreasing  
IF (LLCOLD) THEN
  DO WHILE ( (ZDBTA(JCH-1)-ZDBTA(JCH+1)) > PTHRESH_GRAD .or. &
     & (ZDBTA(JCH-5)-ZDBTA(JCH+1)) > PTHRESH_GRAD .or. &
     & ABS(ZDBTA(JCH)) > PTHRESH_DT .and. &
     & JCH > 1+5 )            
    JCH=JCH-1
!    write(10,*) 'Cold:',JCH,(ZDBTA(JCH-1)-ZDBTA(JCH+1)),PTHRESH_GRAD,ABS(ZDBTA(JCH))
  ENDDO
ELSE
!3.2 if Warm then Progress towards higher channels whilst +ve difference is decreasing
 
  DO WHILE ( (ZDBTA(JCH-1)-ZDBTA(JCH+1)) < -1.0_JPRB*PTHRESH_GRAD .or. &
     & (ZDBTA(JCH-5)-ZDBTA(JCH+1)) < -1.0_JPRB*PTHRESH_GRAD .or. &
     & ABS(ZDBTA(JCH)) > PTHRESH_DT .and. &
     & JCH > 1+5 )              
    JCH=JCH-1 
!    write(10,'(a6,i4,4f10.3)') 'Warm:',JCH,(ZDBTA(JCH-1)-ZDBTA(JCH+1)),&
!               (ZDBTA(JCH-5)-ZDBTA(JCH+1)),PTHRESH_GRAD,ABS(ZDBTA(JCH))
  ENDDO
ENDIF
ICLLEV=JCH-5

!3.4 Check final position is not at higher level than chan_high
! check removed for PSCs and TSCs ...IF (ICLLEV < KCHAN_HIGH) ICLLEV=KCHAN_HIGH

!3.3 Check departure at final position is not outside threshold
IF (ABS(ZDBTA(JCH)) > PTHRESH_DT) ICLLEV=1 !KCHAN_HIGH

!   KCLOUDF(KINDEX(ICLLEV:KNCH))=1
IF (ICLLEV /= 1) KCLOUDF(KINDEX(1:ICLLEV-1))=0

! WRITE(6,*) 'CF_DIGITAL: cloud flags'
! WRITE(6,11) KCLOUDF(KINDEX)
   
10 FORMAT(1X,10F8.3)
11 FORMAT(1X,20I3)

IF (LHOOK) CALL DR_HOOK('CF_DIGITAL',1,ZHOOK_HANDLE)
END SUBROUTINE CF_DIGITAL
