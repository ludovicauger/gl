FUNCTION NAVIGATE(y_index,x_index,sat_long,lat,long)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

!
! Navigation for Meteosat-7 images
!
! Author : Rose Munro ECMWF, April 1997
!

IMPLICIT NONE

!---------------------------------------------------------------------------------
! Declare constants
!---------------------------------------------------------------------------------

REAL(KIND=JPRB), parameter :: h   = 42164.0 - 6378.155
REAL(KIND=JPRB), parameter :: re  = 6378.155
REAL(KIND=JPRB), parameter :: a   = 1.0 / 297.0
REAL(KIND=JPRB), parameter :: rp  = re / (1.0 + a)
REAL(KIND=JPRB), parameter :: pi  = 3.1415926536
REAL(KIND=JPRB), parameter :: cdr = pi / 180.0
REAL(KIND=JPRB), parameter :: crd = 180.0 / pi
REAL(KIND=JPRB), parameter :: deltax = 18.0 / 2500.0
REAL(KIND=JPRB), parameter :: deltay = 18.0 / 2500.0
INTEGER(KIND=JPIM), parameter :: lpsi2 = 1

!---------------------------------------------------------------------------------
! Declare input parameters
!---------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: navigate
INTEGER(KIND=JPIM) :: y_index, x_index
REAL(KIND=JPRB)    :: sat_long, lat, long

!---------------------------------------------------------------------------------
! Declare variables
!---------------------------------------------------------------------------------

REAL(KIND=JPRB) :: x, y, xr, yr, rs, tanx, tany
REAL(KIND=JPRB) :: val1, val2, yk, vmu
REAL(KIND=JPRB) :: cosrf, sinrf, xt, yt, zt, teta

!---------------------------------------------------------------------------------
! Start of main program
!---------------------------------------------------------------------------------

navigate = -1

x  = 1250.5 - real(x_index)
y  = 1250.5 - real(y_index)

xr = x
yr = y
x  = xr * lpsi2 * deltax * cdr
y  = yr * lpsi2 * deltay * cdr
rs = re + h
tanx = tan(x)
tany = tan(y)

val1 = 1.0_JPRB + (tanx * tanx)
val2 = 1.0_JPRB + (tany * tany) * ((1.0_JPRB + a) * (1.0_JPRB + a))

yk = rs / re

IF ((val1*val2) >= ((yk*yk) / ((yk*yk) - 1.0_JPRB))) THEN

   navigate = -1

ELSE

  vmu = (rs-(re*(sqrt((yk*yk)-((yk*yk)-1.0)*val1*val2))))/(val1*val2)

  cosrf = cos(sat_long * cdr)
  sinrf = sin(sat_long * cdr)

  xt   = (rs*cosrf)+(vmu*(tanx*sinrf-cosrf))
  yt   = (rs*sinrf)-(vmu*(tanx*cosrf+sinrf))
  zt   = vmu*tany/cos(x)
  teta = asin(zt/rp)
  lat   = (atan(((tan(teta))*re)/rp))*crd
  long  = -atan(yt/xt)*crd

  long = long + sat_long
  long = - long
  navigate = 0

ENDIF

RETURN
END FUNCTION navigate
