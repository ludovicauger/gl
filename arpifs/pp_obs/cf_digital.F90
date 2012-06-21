SUBROUTINE CF_DIGITAL(KNCH,DBT,INDEX,CHAN_HIGH,CHAN_LOW,THRESH_DT,&
                      THRESH_GRAD,WINDOW,CLOUDF)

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
!    WHERE KNCH       : Number of channels
!          DBT        : Input DBT signal
!          INDEX      : Ranking index for DBT 
!          CHAN_HIGH  : Highest possibly cloud affected channel
!          CHAN_LOW   : Lowest channel considered
!          THRESH_DT  : Solution contaminated threshold
!          THRESH_GRAD: Gradient threshold
!          WINDOW     : Window width for filter
!          CLOUDF     : Cloud flag by channel; 0=clear, 1=cloudy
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
INTEGER_M, INTENT(IN) :: KNCH           ! no. of channels
INTEGER_M, INTENT(IN) :: CHAN_HIGH      ! First channel clear of high stratospheric model errors'
INTEGER_M, INTENT(IN) :: CHAN_LOW       ! Lowest channel considered
INTEGER_M, INTENT(IN) :: WINDOW         ! Window width for smoothing filter
INTEGER_M, INTENT(IN) :: INDEX(KNCH)    ! ranking index for DBT
INTEGER_M, INTENT(OUT):: CLOUDF(KNCH)   ! cloud flags
REAL_B, INTENT(IN) :: THRESH_DT         ! Solution contaminated threshold
REAL_B, INTENT(IN) :: THRESH_GRAD       ! Gradient threshold at which to stop filter procession
REAL_B, INTENT(IN) :: DBT(KNCH)         ! Input ranked DBT signal 

!* 0.2 Local arrays
REAL_B :: DBTA(KNCH+5)                  ! Smoothed-ranked DBT signal (extended to
                                      ! allow for detection algorithm).
INTEGER_M JCH,ICLLEV
LOGICAL LCOLD / .FALSE. / 
!WRITE(NULOUT,*) 'CF_DIGITAL: Sorted dBTs-'
!WRITE(NULOUT,10) DBT(INDEX)

!1. Smooth with boxcar (Moving Average) filter and pad averaged array
 CALL MOVINGA(DBT(INDEX),KNCH,WINDOW,DBTA(6:KNCH+5))
 DBTA(1:5)=DBTA(6)
 
!WRITE(NULOUT,*) 'CF_DIGITAL: Sorted/averaged dBTs-'
!WRITE(NULOUT,10) DBTA(6:KNCH+5) 

!3.  Detection
!3.1 Identify warm or cold start
JCH=CHAN_LOW+5
 IF ((DBTA(JCH-1)-DBTA(JCH+1)) > 0.0) LCOLD=.TRUE.
! write(10,*) JCH-5,DBTA(JCH-1),DBTA(JCH+1),(DBTA(JCH-1)-DBTA(JCH+1)),LCOLD
! write(NULOUT,*) JCH-5,' Start',DBTA(JCH-1),DBTA(JCH+1),(DBTA(JCH-1)-DBTA(JCH+1)),LCOLD
 
!3.2 if Cold then Progress towards higher channels whilst -ve difference is decreasing  
 IF (LCOLD) THEN
   DO WHILE (((DBTA(JCH-1)-DBTA(JCH+1)) > THRESH_GRAD .or. &
           (DBTA(JCH-5)-DBTA(JCH+1)) > THRESH_GRAD .or. &
	   ABS(DBTA(JCH)) > THRESH_DT) .and. &
	   (JCH > CHAN_HIGH+5))
    JCH=JCH-1
!    write(nulout,*) 'Cold:',JCH,(DBTA(JCH-1)-DBTA(JCH+1)),THRESH_GRAD,ABS(DBTA(JCH))
   ENDDO 
 ELSE
!3.2 if Warm then Progress towards higher channels whilst +ve difference is decreasing
 
   DO WHILE (((DBTA(JCH-1)-DBTA(JCH+1)) < (-1.0_JPRB*THRESH_GRAD) .or. &
           (DBTA(JCH-5)-DBTA(JCH+1)) < (-1.0_JPRB*THRESH_GRAD) .or. &
	   ABS(DBTA(JCH)) > THRESH_DT) .and. &
	   (JCH > CHAN_HIGH+5))
    JCH=JCH-1 
!    write(nulout,'(a6,i4,4f10.3)') 'Warm:',JCH,(DBTA(JCH-1)-DBTA(JCH+1)),&
!               (DBTA(JCH-5)-DBTA(JCH+1)),THRESH_GRAD,ABS(DBTA(JCH))
    ENDDO 
 ENDIF
 ICLLEV=JCH-5

!3.4 Check final position is not at higher level than chan_high
 IF (ICLLEV < CHAN_HIGH) ICLLEV=CHAN_HIGH

!3.3 Check departure at final position is not outside threshold
 IF (ABS(DBTA(JCH)) > THRESH_DT) ICLLEV=CHAN_HIGH 

!   CLOUDF(INDEX(ICLLEV:KNCH))=1
    CLOUDF(INDEX(1:ICLLEV-1))=0 

! WRITE(NULOUT,*) 'CF_DIGITAL: cloud flags'
! WRITE(NULOUT,11) CLOUDF(INDEX)
   
10 FORMAT(1X,10F8.3)
11 FORMAT(1X,20I3)

RETURN
END
