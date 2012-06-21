SUBROUTINE CORWHD(PMSCAN, PDIST,KDEP_OBS_len, PWEIGHT)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B,    intent(in) :: PMSCAN, PDIST(:)
INTEGER_M, intent(in) :: KDEP_OBS_len
REAL_B, intent(out)   :: PWEIGHT(:)

!**   SUBROUTINE CORWHD - SUCCESIVE CORRECTION WEIGHTS

!     D. VASILJEVIC     ECMWF     12/10/87
!     S. SAARINEN       ECMWF     30/11/95 (rewritten)

!**   PURPOSE
!     -------

!        FIND OUT SUCCESSVE CORRECTION WEIGHTS FOR HORIZONTAL PART

!**   INTERFACE
!     ---------

!        CALL CORWHD(KLAT,KLON,KVARNO,PCOSLT,PCOSLN,PSINLT,PSINLN,
!                       PMSCAN)
!     WHERE KLAT   = MODEL LATITUDE NUMBER
!           KLON   = MODEL LONGITUDE NUMBER
!           KVARNO = VARIABLE NUMBER
!           PCOSLT = COS OF MODEL LATITUDE
!           PCOSLN = COS OF MODEL LONGITUDE
!           PSINLT = SIN OF MODEL LATITUDE
!           PSINLN = SIN OF MODEL LONGITUDE
!           PMSCAN = INFLUENCING RADIUS

!        CORWHD IS CALLED FROM SUCSST, SUCSNW ETC..

!**   METHOD
!     ------

!        FOR A GIVEN SUCCESSIVE CORRECTION SCAN CHARACTERISTICS SCAN
!     OVER DATA CALCULATING DISTANCES, WEIGHTS, CONTRIBUTIONS FOR THE
!     GIVEN GRID POINT.
!        WEIGHTING FUNCTION USED IS OF A FORM:

!                 2      2
!                RMAX - R
!              W=--------
!                 2      2
!                RMAX + R

!     WHERE W       =  WEIGHT
!           RMAX    =  MAX. RADIUS DISTANCE
!           R       =  ACTUAL DISTANCE

!     THE EXPRESSION USED TO CALCULATE THE DISTANCE IS OF THE FORM:

!              D=(COS(LON )*COS(LON )*COS(LAT )*COS(LAT ) +
!                        I         J         I         J
!                 SIN(LON )*COS(LAT )*SIN(LON )*COS(LAT ) +
!                        I         I         J         J
!                 SIN(LAT )*SIN(LAT ))                    *
!                        I         J
!                 REARTH

!     WHERE D         =    DISTANCE
!           LON /LAT  = LON./LAT. OF ANAL. POINT
!              I    I
!           LON /LAT  = LON./LAT. OF OBS. POINT
!              J    J
!           REARTH    = EARTH'S RADIUS

!**   This has already been calculated in CALC_DISTANCE !!


!**   EXTERNALS
!     ---------


!-----------------------------------------------------------------------

! === END OF INTERFACE BLOCK ===
INTEGER_M :: J
REAL_B :: ZRSMRS, ZDISSQ

!-----------------------------------------------------------------------

!        1.       CALCULATE WEIGHTS
!                 -----------------

1 CONTINUE
ZRSMRS = PMSCAN * PMSCAN

!*          1.1   LOOP OVER INFLUENCING OBSERVATIONS

110 CONTINUE
DO J = 1, KDEP_OBS_len
  ZDISSQ = PDIST(J) * PDIST(J)
  PWEIGHT(j) = (ZRSMRS-ZDISSQ)/(ZRSMRS+ZDISSQ)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
RETURN
END SUBROUTINE CORWHD



