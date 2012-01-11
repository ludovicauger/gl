FUNCTION satproj2geo(igrib_out,ix,iy,xlo,yla)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

!
! From satellite projection to geodetic coordinates
!
! Author : F. Chevallier, Oct 2002, adapted from MAGICS .c code
!  
! Modifications: migrate to grib_api
!   	   C. Lupu	April 2011

use grib_api
IMPLICIT NONE

!
! input variables
!
INTEGER(KIND=JPIM)                           :: satproj2geo! status (-1 if wrong, 0 otherwise)
INTEGER(KIND=JPIM),               INTENT(IN) :: igrib_out  ! handle to message
INTEGER(KIND=JPIM),               INTENT(IN) :: ix         ! index of column in image
INTEGER(KIND=JPIM),               INTENT(IN) :: iy         ! index of row in image
REAL(KIND=JPRB),                  INTENT(OUT):: xlo        ! grid point longitude     (deg)
REAL(KIND=JPRB),                  INTENT(OUT):: yla        ! grid point latitude      (deg)
!
! local variables
!
REAL(KIND=JPRB), PARAMETER :: pflt = 1./298.    ! earth flattening
REAL(KIND=JPRB), PARAMETER :: prd  = 6378.170   ! earth equatorial radius (km)
REAL(KIND=JPRB) :: pis  ! Y coordinate of sub-satellite point
REAL(KIND=JPRB) :: pjs  ! X coordinate of sub-satellite point
REAL(KIND=JPRB) :: pla0 ! Latitude of sub-satellite point  (radians)
REAL(KIND=JPRB) :: plo0 ! Longitude of sub-satellite point (radians)
REAL(KIND=JPRB) :: prs  ! Radii of satellite (km)
REAL(KIND=JPRB) :: pyaw ! Orientation of the grid          (radians)
REAL(KIND=JPRB) :: pri  ! sensor angle resolution y
REAL(KIND=JPRB) :: prj  ! sensor angle resolution x

REAL(KIND=JPRB) :: dl, dp, x, y, z, x1, x2, equad, n, d, dx, dy, dx2, dy2
REAL(KIND=JPRB) :: a, b, c,  rd2, rm,rm2, rs2,v,ptpcx,ptpcy, pi


REAL(KIND=JPRB)                     :: YpInGridLengths
REAL(KIND=JPRB)			    :: XpInGridLengths
REAL(KIND=JPRB)	                    :: latitudeOfSubSatellitePointInDegrees
REAL(KIND=JPRB)	                    :: longitudeOfSubSatellitePointInDegrees
INTEGER(KIND=JPIM)	            :: NrInRadiusOfEarth
REAL(KIND=JPRB)	                    :: orientationOfTheGridInDegrees
INTEGER(KIND=JPIM)                  :: apparentDiameterX,apparentDiameterY



!--------------------------------

 
  pi = ACOS(-1.)

! Process GRIB section 2

  CALL grib_get(igrib_out,'XpInGridLengths',XpInGridLengths)
  CALL grib_get(igrib_out,'YpInGridLengths',YpInGridLengths)
  CALL grib_get(igrib_out,'latitudeOfSubSatellitePointInDegrees', &
       latitudeOfSubSatellitePointInDegrees)
  CALL grib_get(igrib_out,'longitudeOfSubSatellitePointInDegrees',&
       longitudeOfSubSatellitePointInDegrees)
  CALL grib_get(igrib_out,'NrInRadiusOfEarth',NrInRadiusOfEarth)
  CALL grib_get(igrib_out,'orientationOfTheGridInDegrees',&
       orientationOfTheGridInDegrees)
  CALL grib_get(igrib_out,'dx',apparentDiameterX)
  CALL grib_get(igrib_out,'dy',apparentDiameterY)

  pis = XpInGridLengths 
  pjs = YpInGridLengths
  pla0 = latitudeOfSubSatellitePointInDegrees / 180. * pi
  plo0 = longitudeOfSubSatellitePointInDegrees / 180. * pi
  prs  = NrInRadiusOfEarth/ 1.e+6 * prd 
  pyaw = orientationOfTheGridInDegrees / 180. * pi
  pri  = 2. * ASIN( prd / prs )/ apparentDiameterY
  prj  = 2. * ASIN( prd / prs )/ apparentDiameterX

  ptpcx = ix 
  ptpcy = iy 

! Distance from the sub-satellite point
  dx = ptpcx - pjs
  dy = ptpcy - pis

! Axis rotation correction due to yaw angle 
  dx2 = dx*COS(pyaw) + dy*SIN(pyaw)
  dy2 = dy*COS(pyaw) - dx*SIN(pyaw)

! At this stage, the y axis is along the satellite meridian, with same orientation
! The x axis is along the satellite parallel, increasing Westward for both scan modes 0-WE/NS, 1-SN/EW
! change to longitudes increasing Eastward
  dx2 = -dx2

! Field of view angles
  dp = dx2 * prj
  dl = dy2 * pri

! Cartesian coordinates
  rd2 = prd * prd 
  rm  = prd * (1. - pflt)
  rm2 = rm * rm 
  rs2 = prs * prs

 v = (TAN(dp)*TAN(dp)*COS(dp)*COS(dp)*rm2)+(TAN(dl)*TAN(dl)*rd2)
 a = COS(dp)*COS(dp)*rm2 + v
 b = -2.*prs*v
 c = rs2*v-rd2*rm2*COS(dp)*COS(dp)

! Equation Resolution a*x**2+b*x+c=0
 v = (b*b) - (4.*a*c)
IF (v < 0) THEN
  satproj2geo = -1
  RETURN
ENDIF

 x1 = (-b + SQRT(v)) / (2.*a)
 x2 = (-b - SQRT(v)) / (2.*a)

IF ( x1 >= x2)  THEN
  x = x1
ELSE
  x = x2
ENDIF

z = (prs - x) * TAN(dl) / cos(dp)
y = (prs - x) * TAN(dp)

! Geodetic coordinates
equad 	= 2. * pflt - pflt * pflt
IF ( dl > prd/prs) THEN
  yla = pi/2.
ELSEIF ( dl < - prd/prs ) THEN
  yla = - pi/2.
ELSE
  yla = asin(prs * dl / prd)
ENDIF
	
DO 
  n= prd/SQRT(1.0_JPRB-equad*SIN(yla)*SIN(yla))
  yla = ATAN((z + n*equad*SIN(yla))/SQRT(x*x + y*y))
  d = prd/SQRT(1.0_JPRB-equad*SIN(yla)*SIN(yla)) - n
  IF (ABS(d) <= 0.001) EXIT
ENDDO

xlo = ATAN(y/x) + plo0
yla = yla + pla0
xlo = xlo / pi * 180.
yla = yla / pi * 180.
satproj2geo = 0

RETURN
END FUNCTION satproj2geo
