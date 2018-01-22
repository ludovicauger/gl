SUBROUTINE BASCOE_ZENITH_FCT( PLAT, PLON, KJULDAY, KMAXJULDAY, PUT , PSZA)

!**   DESCRIPTION 
!     ----------
!  Calculate solar zenith angle (0-180 degrees)
!      Based on equations given by Paltridge and Platt (/1976/) , Elsevier
!    "Radiative Processes in Meteorology and Climatology", pp. 62-63.
!      Fourier coefficients originally from:
!        Spencer, J.W., 1971, Fourier series representation of the position
!            of the sun, Search, 2:172.
!  NOTE:  this approximate program has no changes from year to year.
!         Only differences with SOCRATES algorithm are eqr, neglected in
!         SOCRATES (-> /= solar elevation eqh) and d, day from start of year,
!         here takes ut in account.
!  INPUT: PLAT - latitude in decimal degrees
!         PLON - longitude in decimal degrees
!         KJULDAY - Day of year from 1 to maxjulday
!         KMAXJULDAY - Max number of day of year (365 or 366 if leap year)
!         PUT  - Greenwich mean time - decimal (22.75 = 45 min after ten pm UT)
!  Edit history:
!       01/04/95  -  Changed evaluation of equations 3.7 and 3.11   -SF-
!                    for better performance
!       03/10/2003 - copied from get_j_split.f, fotran90 function - simonc
!       05/03/2014 - taken over to IFS, V. Huijnen
!-----------------------------------------------------------------------
USE YOMCST   , ONLY : RPI 
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------
REAL(KIND=JPRB)   , INTENT(IN)  ::  PLAT,PLON,PUT
INTEGER(KIND=JPIM), INTENT(IN)  ::  KJULDAY,KMAXJULDAY
REAL(KIND=JPRB)   , INTENT(OUT) ::  PSZA

!-----------------------------------------------------------------------
!  Local variables
!-----------------------------------------------------------------------

!*       0.5   LOCAL VARIABLES
!              ---------------
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
LOGICAL, PARAMETER :: LLDEBUG = .FALSE.
REAL(KIND=JPRB)    :: ZLBUT,ZLZUT, ZRLT, ZD, ZTZ, ZRDECL, ZEQR, ZEQH, ZPT, ZCSZ, zr
REAL(KIND=JPRB)    :: Zsintz, Zcostz, Zsin2tz, Zcos2tz, Zsin3tz, Zcos3tz
INTEGER(KIND=JPIM) :: ierr
REAL(KIND=JPRB),PARAMETER :: ZD2R = 3.141592/180.

! ------------------------------------------------------------------
#include "abor1.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BASCOE_ZENITH_FCT',0,ZHOOK_HANDLE )

! convert to radians
ZRLT = PLAT*ZD2R

! calculate decimal Julian day from start of year:
ZD = REAL( KJULDAY-1, KIND=JPRB ) + PUT/24.

! Equation 3.8 for "day-angle"
ZTZ = 2._JPRB*RPI*ZD/KMAXJULDAY

! Calculate sine and cosine from addition theoremes for better performance.
! The computation of sin2tz, sin3tz, cos2tz and cos3tz is about 5-6 times
! faster than the evaluation of the intrinsic functions
Zsintz = SIN(ZTZ)
Zcostz = COS(ZTZ)
Zsin2tz = 2._JPRB*Zsintz*Zcostz
Zcos2tz = Zcostz*Zcostz  - Zsintz*Zsintz
Zsin3tz = Zsintz*Zcos2tz + Zcostz*Zsin2tz
Zcos3tz = Zcostz*Zcos2tz - Zsintz*Zsin2tz

! Equation 3.7 for declination in radians
ZRDECL = 0.006918_JPRB - 0.399912_JPRB*Zcostz  + 0.070257_JPRB*Zsintz &
     &                 - 0.006758_JPRB*Zcos2tz + 0.000907_JPRB*Zsin2tz &
     &                 - 0.002697_JPRB*Zcos3tz + 0.001480_JPRB*Zsin3tz

! Equation 3.11 for Equation of time  in radians
ZEQR  = 0.000075_JPRB + 0.001868_JPRB*Zcostz  - 0.032077_JPRB*Zsintz &
     &                - 0.014615_JPRB*Zcos2tz - 0.040849_JPRB*Zsin2tz

! convert equation of time to hours:
ZEQH = ZEQR*24._JPRB/(2._JPRB*RPI)

! calculate local hour angle (hours):
ZLBUT = 12._JPRB - ZEQH - PLON*24._JPRB/360_JPRB

! convert to angle from UT
ZLZUT = 15._JPRB*(PUT - ZLBUT)
ZPT = ZLZUT*ZD2R

! Equation 2.4 for cosine of zenith angle
ZCSZ = SIN(ZRLT)*SIN(ZRDECL) + COS(ZRLT)*COS(ZRDECL)*COS(ZPT)
ZR = ACOS(ZCSZ)
! Solar zenith angle (deg)
PSZA = ZR / ZD2R

!-----------------------------------------------------------------------
!  Error reporting: check input and internal time variables
!-----------------------------------------------------------------------
IF( LLDEBUG ) THEN
    ierr = 0
    IF( ABS(PLAT) > 90. .or. ABS(PLON) > 360. ) ierr = 1
    IF( PUT < 0. .or. PUT > 24. ) ierr = ierr + 1
    IF( KJULDAY < 1 .or. KJULDAY > KMAXJULDAY ) ierr = ierr + 100
    IF( PSZA < 0. .or. PSZA > 180. ) ierr = ierr + 1000
    IF( ierr > 0 ) THEN
      WRITE(NULOUT,*) 'ZENITH_FCT error: ierr= ',ierr
      WRITE(NULOUT,*) '   in:  lat,lon,KJULDAY,PUT= ',PLAT,PLON,KJULDAY,PUT
      WRITE(NULOUT,*) '   out: ZENITH_FCT= ',PSZA
      CALL ABOR1(" BASCOE_ZENITH_FCT: ZENITH_FCT FAILED ")
    ENDIF
ENDIF


IF (LHOOK) CALL DR_HOOK('BASCOE_ZENITH_FCT',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_ZENITH_FCT

