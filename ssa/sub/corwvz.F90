SUBROUTINE CORWVZ(PMXHDF,PMODOR, PHT, PDEPAR,KDEP_OBS, KDEP_OBS_len,PWEIGHT)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B,    intent(in) :: PMODOR,PMXHDF, PHT(:), PDEPAR(:)
INTEGER_M, intent(in) :: KDEP_OBS(:), KDEP_OBS_len
REAL_B, intent(inout) :: PWEIGHT(:)

!**   SUBROUTINE CORWVZ - SUCCESIVE CORRECTION WEIGHTS VERTICAL PART

!     D. VASILJEVIC     ECMWF     12/10/87
!     S. SAARINEN       ECMWF     30/11/95 (rewritten)

!**   PURPOSE
!     -------

!        FIND OUT SUCCESSVE CORRECTION WEIGHTS FOR VERTICAL PART
!     (BEING FUNCTION OF HEIGHT)

!**   INTERFACE
!     ---------

!        CALL CORWVZ(KLAT,KLON,KVARNO,PMODOR,PMXHDF)
!     WHERE YANTYP = ANALYSIS TYPE
!           KLAT   = LATITUDE POINT
!           KLON   = LONGITUDE POINT
!           KVARNO = VARIABLE NUMBER
!           PMODOR = MODEL OROGRAPHY HEIGHT
!           PMXHDF = MAX. HEIGHT DIFFERENCE ALLOWED

!        CORWVZ IS CALLED FROM SUCSNW ETC..

!**   METHOD
!     ------

!        FOR A GIVEN SUCCESSIVE CORRECTION SCAN CHARACTERISTICS SCAN
!     OVER DATA CALCULATING DISTANCES AND WEIGHTS FOR A GIVEN GRID
!     POINT.
!        WEIGHTING FUNCTION USED IS OF A FORM:

!                 2      2
!                ZMAX - Z
!              W=--------
!                 2      2
!                ZMAX + Z

!     WHERE W       =  WEIGHT
!           ZMAX    =  MAX HEIGHT DISTANCE
!           Z       =  ACTUAL HEIGHT DISTANCE

!**   EXTERNALS
!     ---------

!-----------------------------------------------------------------------


! === END OF INTERFACE BLOCK ===
INTEGER_M :: j, jj
REAL_B :: ZHDMHD, ZVDIS, ZAVDIS, ZVERD2, ZTOP, ZBOT
REAL_B :: ztmp0, ztmp1


!-----------------------------------------------------------------------

!        1.       CALCULATE WEIGHTS WITH RESPECT TO VERTICAL DISTANCE
!                 ---------------------------------------------------

1 CONTINUE
ZHDMHD = PMXHDF * PMXHDF

!*          1.1   LOOP OVER INFLUENCING OBSERVATIONS

110 CONTINUE
DO J = 1, KDEP_OBS_len

!*          1.2.1 CALCULATE VERTICAL DISTANCE  TO ALL OBSERVATIONS
!                 FOR GIVEN LATITUDE ROW AND WEIGHTS FOR SNOW

  121 CONTINUE
  jj = KDEP_OBS(J)

  ZVDIS       =PMODOR - PHT(jj)
  ZAVDIS      =ABS(ZVDIS)
  ZVERD2      =ZAVDIS * ZAVDIS
  ZTOP        =ZHDMHD - ZVERD2
  ZBOT        =ZHDMHD + ZVERD2



!**   Absolute height difference can be beyond the limits ...

  if (ZAVDIS <= PMXHDF) then
    ztmp0 = PWEIGHT(j) * (ZTOP/ZBOT)
  else
    ztmp0 = 0
  endif

  if (ZVDIS > 0) then

!**   Observation point is in the valley & model point at the mountain

    if (PDEPAR(jj) > 0) then
!--   Observation point indicates snow increase 
!     => KEEP THE INCREASE; ultimately    +ABS(PWEIGHT(j) * PDEPAR(jj))
      ztmp1 = PWEIGHT(j)
    else
!--   Observation point indicates snow decrease (or nothing)
!     => APPLY LESS DECREASE; ultimately  -ABS(ztmp0 * PDEPAR(jj)),
!        where 0<= ztmp0 < PWEIGHT(j)
      ztmp1 = ztmp0
    endif

  else

!**   Observation point is at the mountain & model point in the valley

    if (PDEPAR(jj) > 0) then
!--   Observation point indicates snow increase (now at the mountain)
!     => APPLY LESS INCREASE; ultimately   +ABS(ztmp0 * PDEPAR(jj)),
!        where 0<= ztmp0 < PWEIGHT(j)
      ztmp1 = ztmp0
    else
!--   Observation point indicates snow decrease (or nothing)
!     => KEEP THE DECREASE; ultimately    -ABS(PWEIGHT(j) * PDEPAR(jj))
      ztmp1 = PWEIGHT(j)
    endif

  endif

  PWEIGHT(j) = ztmp1

ENDDO

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
RETURN
END SUBROUTINE CORWVZ



