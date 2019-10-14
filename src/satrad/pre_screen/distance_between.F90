!---------------------------------------------------------------------------------
! Determine the shortest distance along the earth's surface between two
! pairs of longitude and latitude. 

! This uses the traditional "haversine" formula for great circle distances
! on a sphere, widely documented on the internet. The earth is approximated 
! as a sphere. The basic formula is computationally unstable for points 
! opposite each other across the sphere, but ASIN(MIN(1,SQRT(A))) fixes that 
! adequately. This formula has the advantage that it is accurate for very 
! small displacements.

! Input:
!  PLAT1, PLON1, PLAT2, PLON2 - lats and lons of the two points in radians

! Returns
!  DISTANCE_BETWEEN - great circle distance between the two points in metres
!
! 01-Aug-2007  Alan Geer    For BUFR grid pre-screening
! 14-May-2008  Alan Geer    Stop using IFS dependency YOMCST and hardcode ZRA
! 15-Jan-2014  M. Kazumori  Add optional flag to select output unit
!
!---------------------------------------------------------------------------------

FUNCTION DISTANCE_BETWEEN( PLAT1, PLON1, PLAT2, PLON2, LRADIANS)

USE PARKIND1, ONLY: JPRB, JPRD

IMPLICIT NONE

REAL (KIND=JPRD) :: DISTANCE_BETWEEN
REAL (KIND=JPRD), INTENT(IN) :: PLAT1, PLON1, PLAT2, PLON2
LOGICAL,OPTIONAL :: LRADIANS

REAL (KIND=JPRD) :: ZDLON, ZDLAT, ZA, ZC
LOGICAL :: LRETURN_RADIANS

! Formerly we were relying on the IFS constants and using sucst(), which is
! dangerous. Now this parameter needs to mirror ifs/setup/sucst.F90 :
REAL (KIND=JPRD), PARAMETER :: ZRA = 6371229._JPRB

ZDLON = PLON2 - PLON1
ZDLAT = PLAT2 - PLAT1
ZA = (SIN(ZDLAT/2.0_JPRB))**2 + COS(PLAT1) * COS(PLAT2) * (SIN(ZDLON/2.0_JPRB))**2
ZC = 2.0_JPRB * ASIN( MIN(1.0_JPRB,SQRT(ZA)) ) ! angular distance in radians

LRETURN_RADIANS=.false.
IF(present(LRADIANS)) THEN
  LRETURN_RADIANS=LRADIANS
ENDIF

IF(LRETURN_RADIANS) THEN
  DISTANCE_BETWEEN = ZC                          ! in radians
ELSE
DISTANCE_BETWEEN = ZRA * ZC                    ! in metres
ENDIF

END
