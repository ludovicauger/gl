!
! These subroutine calculate information on satellite (azimuth angle)
! for microwave imagers (TMI, SSMIS)
! called from bufr_screen_***_1d.F90
!
!                              21 Aug. 2013  Masahiro Kazumori
!
! 29-05-2014  Peter Lean    Extracted azimuth calculation into separate function calc_azimuth.F90
! 21-10-2014  Alan  Geer    Return code error code (and reject data) for failed computations
!
subroutine obs_az_ang_cal_conic(latdeg,londeg,azm,scannum,error)
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  implicit none

  integer(JPIM),intent(in) :: scannum
  real(JPRB),intent(in)  :: latdeg(scannum)
  real(JPRB),intent(in)  :: londeg(scannum)
  real(JPRB),intent(out) :: azm(scannum) ! satellite azimuth angle (deg)
  integer(JPIM),intent(out) :: error ! 0 = all OK ; Not 0 = failed to compute azimuth

  REAL     (KIND=JPRB)  :: PI_R8=3.14159265359
!  real(JPRB),parameter :: deg2rad = pi_r8 / 180.d0
  real(JPRB) :: deg2rad
  real(JPRB) :: lat(scannum), lon(scannum) ! radian
  real(JPRB) :: latM, lonM ! midpoint of scan edge
  real(JPRB) :: latB, lonB ! midpoint of observation
  real(JPRB) :: latS, lonS ! satellite position
  real(JPRB) :: dlon
  real(JPRB) :: distBM, distBS
  real(JPRB) :: distOS(2)
  real(JPRB) :: sinNMS, cosNMS
  integer(JPIM) :: iscan

  ! for secant method
  integer(JPIM) :: iold, inow, inew, loop
  real(JPRB),dimension(3) :: func, distMS ! old,now,new
  ! tuning parameter
  integer(JPIM),parameter :: loopmax=10
  real(JPRB),parameter :: epsilon = 1.d-6
  logical,parameter :: lradians=.true.

#include "satmidpoint.h"
#include "distance_between.h"
#include "calc_azimuth.h"

  deg2rad = pi_r8 / 180.d0

  azm(:) = 0.0_JPRB

  error = 0
  if ( scannum <= 2 ) then
  ! -- failed
    error = 1
    return
  end if

  lat(1:scannum) = latdeg(1:scannum) * deg2rad
  lon(1:scannum) = londeg(1:scannum) * deg2rad

  call SatMidpoint(lat(1),lon(1),lat(scannum),lon(scannum),latM,lonM)
  if ( mod(scannum,2) == 0 ) then
    call SatMidpoint(lat(scannum/2),lon(scannum/2),lat(scannum/2+1),lon(scannum/2+1),latB,lonB)
  else
    latB = lat(scannum/2+1)
    lonB = lon(scannum/2+1)
  end if
  distBM=distance_between(latB,lonB,latM,lonM,lradians)

  if ( distBM <= epsilon ) then
    ! Failed - get divide by zero later
    error = 2
    return
  end if

  ! N: North Pole
  ! M: midpoint of scan edge
  ! B: midpoint of observation
  ! S: satellite position
  ! -- law of sines
  ! sin(NMB) = sin(distNB) * sin(BNM) / sin(distBM)
  !  lhs = sin(pi-NMB)
  !      = sin(NMS)
  !  rhs = sin(pi/2-latB) * sin(lonB-lonM) / sin(distBM)
  !      = cos(latB) * sin(lonB-lonM) / sin(distBM)
  sinNMS = cos(latB) * sin(lonB-lonM) / sin(distBM)

  ! -- law of sines and cosines
  ! sin(distBM)*cos(NMB) = cos(distNB)*sin(distNM) - sin(distNB)*cos(distNM)*cos(BNM)
  !  rhs = cos(pi/2-latB)*sin(pi/2-latM) - sin(pi/2-latB)*cos(pi/2-latM)*cos(lonB-lonM)
  !      = sin(latB)*cos(latM) - cos(latB)*sin(latM)*cos(lonB-lonM)
  !  cos(NMS) = cos(pi-NMB)
  !           = - cos(NMB)
  cosNMS = - ( sin(latB)*cos(latM) - cos(latB)*sin(latM)*cos(lonB-lonM) ) / sin(distBM)

  ! use secant method
  iold = 1
  inow = 2
  inew = 3
  distMS(iold) = distBM * 0.5
  distMS(inow) = distBM * 0.3
  do loop=1,2 ! iold and inow
    if ( abs(lat(1)-lat(scannum)) < 1.d-2 ) then
      ! -- while 180-degree yaw maneuver?
      dlon = lon(1)-lon(scannum)
      if ( abs(dlon) > pi_r8 ) then
        if ( dlon > 0 ) then
          dlon = dlon - pi_r8
        else
          dlon = dlon + pi_r8
        end if
      end if

      ! -- use first order Taylor expansion
      if ( latM<latB ) then
        latS = latM - distMS(loop)
        lonS = lonM + distMS(loop) * (lat(1)-lat(scannum)) / dlon
      else
        latS = latM + distMS(loop)
        lonS = lonM - distMS(loop) * (lat(1)-lat(scannum)) / dlon
      end if
    else
      ! -- law of cosines
      ! cos(distNS) = cos(distMS)*cos(distNM) + sin(distMS)*sin(distNM)*cos(NMS)
      !  lhs = cos(pi/2-latS)
      !      = sin(latS)
      !  rhs = cos(distMS)*cos(pi/2-latM) + sin(distMS)*sin(pi/2-latM)*cos(NMS)
      !      = cos(distMS)*sin(latM) + sin(distMS)*cos(latM)*cos(NMS)
      latS = asin( cos(distMS(loop)) * sin(latM) + sin(distMS(loop)) * cos(latM) * cosNMS )
      ! -pi/2 <= asin <= pi/2

      ! -- law of sines
      ! sin(distNS)/sin(NMS) = sin(distMS)/sin(MNS)
      !  sin(distNS) = sin(pi/2-latS)
      !              = cos(latS)
      !  sin(MNS) = sin(lonM-lonS)
      lonS = lonM - asin( sin(distMS(loop)) * sinNMS / cos(latS) )
    end if

    distBS=distance_between(latB,lonB,latS,lonS,lradians)
    distOS(1)=distance_between(lat(1),lon(1),latS,lonS,lradians)
    distOS(2)=distance_between(lat(scannum),lon(scannum),latS,lonS,lradians)
    if ( abs(distOS(1)-distOS(2)) > 1.d-3 ) then
      ! -- failed
      error = 3
      return
    end if
    !func(loop) = distBS - distOS(1)
    func(loop) = ( distBS - distOS(1) ) ** 2 + ( distBS - distOS(2) ) ** 2
  end do

  do loop=1, loopmax
    if ( distMS(inow) > distBM*10 ) then
      ! -- failed
      error = 4
      return
    end if
    if ( abs(func(inow)) < epsilon ) exit
    distMS(inew) = ( func(inow) * distMS(iold) - func(iold) * distMS(inow) ) &
    &             / ( func(inow) - func(iold) )

    if ( abs(lat(1)-lat(scannum)) < 1.d-2 ) then
      ! -- while 180-degree yaw maneuver?
      lonS = lonB
      if ( latM<latB ) then
        latS = latM - distMS(inew)
        lonS = lonM + distMS(inew) * (lat(1)-lat(scannum)) / dlon
      else
        latS = latM + distMS(inew)
        lonS = lonM - distMS(inew) * (lat(1)-lat(scannum)) / dlon
      end if
    else
      latS = asin( cos(distMS(inew)) * sin(latM) + sin(distMS(inew)) * cos(latM) * cosNMS )
      lonS = lonM - asin( sin(distMS(inew)) * sinNMS / cos(latS) )
    end if
    distBS = distance_between(latB,lonB,latS,lonS,lradians)
    distOS(1) = distance_between(lat(1),lon(1),latS,lonS,lradians)
    distOS(2) = distance_between(lat(scannum),lon(scannum),latS,lonS,lradians)
    !func(inew) = distBS - distOS(1)
    func(inew) = ( distBS - distOS(1) ) ** 2 + ( distBS - distOS(2) ) ** 2
    iold = inow
    inow = inew
    inew = 6 - iold - inow
  end do

  if ( loop >= loopmax ) then
  ! -- failed
    error = 5
    return
  end if

!write(6,'(3F12.6)') (/ lon(1),lat(1) /) *180 /pi_r8, -1.0
!write(6,'(3F12.6)') (/ lon(scannum),lat(scannum) /) *180 /pi_r8, 1.0
!write(6,'(3F12.6)') (/ lonS,latS /) *180 /pi_r8, inc*0.5

  do iscan=1,scannum
    azm(iscan) = calc_azimuth(lat(iscan),lon(iscan),latS,lonS)
  end do

  return
end subroutine obs_az_ang_cal_conic
