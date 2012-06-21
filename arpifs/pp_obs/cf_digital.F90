SUBROUTINE CF_DIGITAL(KNCH,PDBT,KINDEX,KCHAN_HIGH,KCHAN_LOW,PTHRESH_DT,&
                      PTHRESH_GRAD,KWINDOW,KCLOUDF)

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
!          KCHAN_HIGH  : Highest possibly cloud affected channel
!          KCHAN_LOW   : Lowest channel considered
!          PTHRESH_DT  : Solution contaminated threshold
!          PTHRESH_GRAD: Gradient threshold
!          KWINDOW     : Window width for filter
!          KCLOUDF     : Cloud flag by channel; 0=clear, 1=cloudy
!
!**  EXTERNALS
!    ---------
!    MOVINGA
!
!    MODIFICATIONS
!    -------------
!    NONE
!*   -----------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR

IMPLICIT NONE

!* 0.1 Global arrays
!- parameters
INTEGER_M, INTENT(IN) :: KNCH            ! no. of channels
INTEGER_M, INTENT(IN) :: KCHAN_HIGH      ! First channel clear of high stratospheric model errors'
INTEGER_M, INTENT(IN) :: KCHAN_LOW       ! Lowest channel considered
INTEGER_M, INTENT(IN) :: KWINDOW         ! Window width for smoothing filter
INTEGER_M, INTENT(IN) :: KINDEX(KNCH)     ! ranking index for DBT
INTEGER_M, INTENT(OUT):: KCLOUDF(KNCH)   ! cloud flags
REAL_B, INTENT(IN) :: PTHRESH_DT         ! Solution contaminated threshold
REAL_B, INTENT(IN) :: PTHRESH_GRAD       ! Gradient threshold at which to stop filter procession
REAL_B, INTENT(IN) :: PDBT(KNCH)         ! Input ranked DBT signal 

!* 0.2 Local arrays
REAL_B :: ZDBTA(KNCH+5)                  ! Smoothed-ranked DBT signal (extended to
                                      ! allow for detection algorithm).
INTEGER_M JCH,ICLLEV,JMIN(1)
INTEGER_M KCHAN_START     ! channel to start filtering 
LOGICAL LLCOLD / .TRUE. / 
!WRITE(6,*) 'CF_DIGITAL: Sorted dBTs-'
!WRITE(6,10) PDBT(KINDEX)

!1. Smooth with boxcar (Moving Average) filter and pad averaged array
CALL MOVINGA(PDBT(KINDEX),KNCH,KWINDOW,ZDBTA(6:KNCH+5))
ZDBTA(1:5)=ZDBTA(6)
 
!WRITE(6,*) 'CF_DIGITAL: Sorted/averaged dBTs-'
!WRITE(6,10) ZDBTA(6:KNCH+5) 

!3.  Detection

!Find KCHAN_START - channel to start filtering process
   JMIN=MINLOC(ZDBTA(KCHAN_HIGH+5:KNCH+5))
   KCHAN_START=KCHAN_HIGH+5+JMIN(1)-1
   KCHAN_START=MIN(KCHAN_START,KNCH+4) !to allow grad check at bounds


 IF (ABS(ZDBTA(KCHAN_START)) < PTHRESH_DT .AND. ZDBTA(KNCH+5) < PTHRESH_DT ) THEN
  !Quick exit
  KCLOUDF(KINDEX(1:KNCH))=0
  RETURN

 ELSEIF (ABS(ZDBTA(KCHAN_START)) < PTHRESH_DT .AND. ZDBTA(KNCH+5) > PTHRESH_DT ) THEN
  !Warm cloud start at bottom channel
  LLCOLD=.FALSE.
  KCHAN_START=KNCH+4

 ELSEIF (ZDBTA(KCHAN_START) < -1.0_JPRB * PTHRESH_DT) THEN
  !Cold cloud start at min KCHAN_START 
  LLCOLD=.TRUE.
  
 ELSEIF (ZDBTA(KCHAN_START) > PTHRESH_DT ) THEN
  !Warm cloud start at KSTART
  LLCOLD=.FALSE.
 ENDIF



JCH=KCHAN_START
 
!3.2 if Cold then Progress towards higher channels whilst -ve difference is decreasing  
IF (LLCOLD) THEN
  DO WHILE ( (ZDBTA(JCH-1)-ZDBTA(JCH+1)) > PTHRESH_GRAD .or. &
   (ZDBTA(JCH-5)-ZDBTA(JCH+1)) > PTHRESH_GRAD .or. &
   ABS(ZDBTA(JCH)) > PTHRESH_DT .and. &
   JCH > KCHAN_HIGH+5 )
    JCH=JCH-1
!    write(10,*) 'Cold:',JCH,(ZDBTA(JCH-1)-ZDBTA(JCH+1)),PTHRESH_GRAD,ABS(ZDBTA(JCH))
  ENDDO
ELSE
!3.2 if Warm then Progress towards higher channels whilst +ve difference is decreasing
 
  DO WHILE ( (ZDBTA(JCH-1)-ZDBTA(JCH+1)) < -1.0_JPRB*PTHRESH_GRAD .or. &
   (ZDBTA(JCH-5)-ZDBTA(JCH+1)) < -1.0_JPRB*PTHRESH_GRAD .or. &
   ABS(ZDBTA(JCH)) > PTHRESH_DT .and. &
   JCH > KCHAN_HIGH+5 )
    JCH=JCH-1 
!    write(10,'(a6,i4,4f10.3)') 'Warm:',JCH,(ZDBTA(JCH-1)-ZDBTA(JCH+1)),&
!               (ZDBTA(JCH-5)-ZDBTA(JCH+1)),PTHRESH_GRAD,ABS(ZDBTA(JCH))
  ENDDO
ENDIF
ICLLEV=JCH-5

!3.4 Check final position is not at higher level than chan_high
IF (ICLLEV < KCHAN_HIGH) ICLLEV=KCHAN_HIGH

!3.3 Check departure at final position is not outside threshold
IF (ABS(ZDBTA(JCH)) > PTHRESH_DT) ICLLEV=KCHAN_HIGH 

!   KCLOUDF(KINDEX(ICLLEV:KNCH))=1
KCLOUDF(KINDEX(1:ICLLEV-1))=0 

! WRITE(6,*) 'CF_DIGITAL: cloud flags'
! WRITE(6,11) KCLOUDF(KINDEX)
   
10 FORMAT(1X,10F8.3)
11 FORMAT(1X,20I3)

RETURN
END SUBROUTINE CF_DIGITAL
