      SUBROUTINE TIMDIF(KDATE,KTIME,PTIM)

!**** SUBROUTINE TIMDIF - OBS. ANAL. TIME DIFFERENCE

!        D. VASILJEVIC     ECMWF      20/10/1994

!     PURPOSE
!     -------

!        FIND THE TIME DIFFERENCE IN MINUTES BETWEEN THE OBSERVATION
!     AND ANALYSIS TIMES.

!**   INTERFACE
!     ---------

!        CALL TIMDIF(KDATE,KTIME,PTIM)

!     WHERE 
!           KDATE  = OBSERVATION DATE
!           KTIME  = OBSERVATION TIME
!           PTIM   = TIME DIFFERENCE IN MINUTES

!     TIMDIF IS CALLED BY

!     METHOD
!     ------

!        SIMPLE SUBTRACTION

!-----------------------------------------------------------------------



      USE YOMGLP   , ONLY : NANCDY   ,NANMIN
      USE YOMNUMC  , ONLY : NMDI     ,NHOUPDAY ,NMINPHOU
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!        1.       FIND OUT TIME DIFFERENCE
!                 ------------------------

      IDATE  = KDATE
      ITIME  = KTIME

!*          1.1   CHECK OBSERVATION TIME AND DATE

      IF(IDATE.EQ.NMDI.OR.
     &   ITIME.EQ.NMDI    )             THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE TIMDIF'')')  
        WRITE(NOUT,'('' EITHER OBS. DATE OR TIME NOT DEFINED'')')  
        CALL ENDRUN
      ENDIF

!*          1.1.1 OBS. CENTURY DATE

      IRET   = 0
      ICNDAY = IYMD2CD(IDATE,IRET)
      IF(IRET.NE.0)     THEN
        WRITE(NOUT,'(''0TIMDIF; ERROR: '',I10,
     &               '' IN IYMD2CD'')') IRET
        CALL ENDRUN
      ENDIF

!*          1.2   TIME DIFFERENCE

      ICNDDIF     =     ICNDAY - NANCDY
      ITIMO100    =     ITIME /100
      PTIM        =     REAL(ICNDDIF*NHOUPDAY*NMINPHOU +
     &                        ITIMO100*NMINPHOU +
     &                        (ITIME-ITIMO100*100) -
     &                        NANMIN                     )

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE TIMDIF
