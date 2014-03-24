!
! These subroutine calculate information on satellite (azimuth angle)
! for microwave imagers (TMI, SSMIS)
! called from bufr_screen_***_1d.F90
!
!                              21 Aug. 2013  Masahiro Kazumori
!
subroutine obs_az_ang_cal_conic(latdeg,londeg,azm,scannum)
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  implicit none

#include "distance_between.h"

  REAL     (KIND=JPRB)  :: PI_R8=3.14159265359
  integer(JPIM),intent(in) :: scannum
  real(JPRB),intent(in)  :: latdeg(scannum)
  real(JPRB),intent(in)  :: londeg(scannum)
  real(JPRB),intent(out) :: azm(scannum) ! satellite azimuth angle (deg)

!  real(JPRB),parameter :: rad2deg = 180.d0 / pi_r8
!  real(JPRB),parameter :: deg2rad = pi_r8 / 180.d0
  real(JPRB) :: rad2deg
  real(JPRB) :: deg2rad
  real(JPRB) :: lat(scannum), lon(scannum) ! radian
  real(JPRB) :: latM, lonM ! midpoint of scan edge
  real(JPRB) :: latB, lonB ! midpoint of observation
  real(JPRB) :: latS, lonS ! satellite position
  real(JPRB) :: dlon
  real(JPRB) :: distBM, distBS
  real(JPRB) :: distOS(2)
  real(JPRB) :: sinNMS, cosNMS
  real(JPRB) :: azmsin, azmcos
  integer(JPIM) :: iscan

  ! for secant method
  integer(JPIM) :: iold, inow, inew, loop
  real(JPRB),dimension(3) :: func, distMS ! old,now,new
  ! tuning parameter
  integer(JPIM),parameter :: loopmax=10
  real(JPRB),parameter :: epsilon = 1.d-6
  logical,parameter :: lradians=.true.

  rad2deg = 180.d0 / pi_r8
  deg2rad = pi_r8 / 180.d0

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
      azm = 0.d0
      return
    end if
    !func(loop) = distBS - distOS(1)
    func(loop) = ( distBS - distOS(1) ) ** 2 + ( distBS - distOS(2) ) ** 2
  end do

  do loop=1, loopmax
    if ( distMS(inow) > distBM*10 ) then
      ! -- failed
      azm = 0.d0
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
    azm = 0.d0
    return
  end if

!write(6,'(3F12.6)') (/ lon(1),lat(1) /) *180 /pi_r8, -1.0
!write(6,'(3F12.6)') (/ lon(scannum),lat(scannum) /) *180 /pi_r8, 1.0
!write(6,'(3F12.6)') (/ lonS,latS /) *180 /pi_r8, inc*0.5

  do iscan=1,scannum
    ! -- recalculate
    distOS(1) = distance_between(lat(iscan),lon(iscan),latS,lonS,lradians)

    ! -- law of sines
    ! sin(distNS)/sin(NOS) = sin(distOS)/sin(ONS)
    !  NOS = azimuth angle
    !  ONS = lonO - lonS
    !  sin(distNS) = sin(pi/2-latS)
    !              = cos(latS)
    azmsin = cos(latS) / sin(distOS(1)) * sin(lon(iscan)-lonS)
    azmsin = max( -1.d0, min( 1.d0, azmsin ) )
    azmsin = asin(azmsin) ! -pi/2 <= asin <= pi/2

    ! -- law of cosines
    ! cos(distNS) = cos(distNO)*cos(distOS) + sin(distNO)*sin(distOS)*cos(NOS)
    azmcos = ( sin(latS) - sin(lat(iscan))*cos(distOS(1)) ) / ( cos(lat(iscan))*sin(distOS(1)) )
    azmcos = max( -1.d0, min( 1.d0, azmcos ) )
    azmcos = acos(azmcos) ! 0 <= acos <= pi
    if ( azmsin>0 ) azmcos = - azmcos

    azm(iscan) = azmcos

    !! -pi < azm <= pi
    if ( azm(iscan) >= pi_r8 ) azm(iscan) = azm(iscan) - 2.d0*pi_r8
    if ( azm(iscan) < -pi_r8 ) azm(iscan) = azm(iscan) + 2.d0*pi_r8

    ! 0 <= azm < 2*pi
    !if ( azm(iscan) > 2.d0*pi_r8 ) azm(iscan) =  azm(iscan) - 2.d0*pi_r8
    !if ( azm(iscan) == 2.d0*pi_r8 ) azm(iscan) = 0.d0
    !if ( azm(iscan) <  0 )          azm(iscan) = azm(iscan) + 2.d0*pi_r8
  end do
  azm(1:scannum) = azm(1:scannum) * rad2deg

  ! Ensure azimuth angle is in range 0-360, to make it easy to pass through bufr fields
  azm = modulo(azm,360.0_JPRB)

  return
end subroutine obs_az_ang_cal_conic

subroutine SatMidpoint(latA,lonA,latC,lonC,latM,lonM)
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  implicit none
  INTERFACE
    REAL (KIND=JPRB) FUNCTION DISTANCE_BETWEEN( PLAT1, PLON1, PLAT2, PLON2, LRADIANS)
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      REAL (KIND=JPRB), INTENT(IN) :: PLAT1, PLON1, PLAT2, PLON2
      LOGICAL,INTENT(IN),OPTIONAL :: LRADIANS
    END FUNCTION DISTANCE_BETWEEN
  END INTERFACE
  REAL     (KIND=JPRB)  :: PI_R8=3.14159265359
  real(JPRB),intent(in)  :: latA, lonA ! radian
  real(JPRB),intent(in)  :: latC, lonC
  real(JPRB),intent(out) :: latM, lonM ! midpoint

!  real(JPRB),parameter :: rad2deg = 180.d0 / pi_r8
  real(JPRB) :: rad2deg
  real(JPRB),parameter :: minimum_diff = 1.d-8
  real(JPRB) :: tanlonM, coslonM, coslatM
  real(JPRB) :: tanlonM_denomi
  real(JPRB) :: dist
  real(JPRB) :: lonM1, lonM2
  logical,parameter :: lradians=.true.

  rad2deg = 180.d0 / pi_r8

  ! -- special case
  if ( lonA == lonC ) then
    ! -- difference between lonA and lonC is 0
    lonM = lonA
    latM = (latA+latC) * 0.5d0
    return
  else if ( abs( abs(lonA-lonC) - pi_r8/0.5d0 ) < minimum_diff  ) then
    ! -- difference between lonA and lonC is pi
    if ( abs(latA) >= abs(latC) ) then
      lonM = lonC
      if ( latA >= 0 ) then
        latM = ( pi_r8 - latA - latC ) * 0.5d0
      else
        latM = - ( pi_r8 - latA - latC ) * 0.5d0
      end if
    else
      lonM = lonA
      if ( latC >= 0 ) then
        latM = ( pi_r8 - latA - latC ) * 0.5d0
      else
        latM = - ( pi_r8 - latA - latC ) * 0.5d0
      end if
    end if
    return
  else if ( abs( abs(latA) - pi_r8/0.5d0 ) < minimum_diff ) then
    ! -- point A is north/south pole
    latM = (latA+latC) * 0.5d0
    lonM = lonC
    return
  else if ( abs( abs(latC) - pi_r8/0.5d0 ) < minimum_diff ) then
    ! -- point C is north/south pole
    latM = (latA+latC) * 0.5d0
    lonM = lonA
    return
  else if ( abs(latA+latC) < minimum_diff ) then
    latM = 0.d0
    lonM = (lonA+lonC) * 0.5d0
    if ( lonA*lonC <= 0 .and. abs(lonA-lonC) > pi_r8 ) then
      if ( lonM<0 ) then
        lonM = lonM + pi_r8
      else
        lonM = lonM - pi_r8
      end if
    end if
    return
  end if

  dist = distance_between(latA,lonA,latC,lonC,lradians)

  ! -- law of sines for tri. NAC
  !  sin(distNC)/sin(NAC) = sin(distAC)/sin(CNA)
  !    cos(latC)/sin(NAC) = sin(dist)/sin(latA-latC)   ... 1)
  ! -- law of sines for tri. NAM
  !  sin(distNM)/sin(NAM) = sin(distAM)/sin(MNA)
  !    cos(latM)/sin(NAM) = sin(dist/2)/sin(latA-latM) ... 2)
  ! -- from 1) and 2)
  !    cos(latC)/cos(latM) = sin(dist)/sin(dist/2) * sin(lonA-lonM)/sin(lonA-lonC)
  !                                                    ... 3)
  ! -- in the similar way for tri. NAC, NCM
  !    cos(latA)/cos(latM) = sin(dist)/sin(dist/2) * sin(lonM-lonC)/sin(lonA-lonC)
  !                                                    ... 4)
  ! -- from 3) and 4)
  !    cos(latC)/cos(latA) = - sin(lonA-lonM)/sin(lonC-lonM)
  !    rhs = -   ( sin(lonA)*cos(lonM) - cos(lonA)*sin(lonM) )
  !            / ( sin(lonC)*cos(lonM) - cos(lonC)*sin(lonM) )
  !        = -   ( sin(lonA) - cos(lonA)*tan(lonM) )
  !            / ( sin(lonC) - cos(lonC)*tan(lonM) )
  !    cos(latC) * ( sin(lonC) - cos(lonC)*tan(lonM) )
  !        = - cos(latA) * ( sin(lonA) - cos(lonA)*tan(lonM) )
  !    tan(lonM) * ( cos(latA) * cos(lonA) + cos(latC) * cos(lonC) )
  !        = cos(latA) * sin(lonA) + cos(latC) * sin(lonC)
  tanlonM_denomi = cos(latA) * cos(lonA) + cos(latC) * cos(lonC)
  if ( abs( tanlonM_denomi ) < 1.d-20 ) then
    lonM1 = pi_r8 * 0.5d0
    lonM2 = lonM1 - pi_r8
    ! -- from 8) as stated below
    coslatM = max( -1.d0, min( 1.d0, &
    &           cos(latC) / ( 2.d0 * cos(dist*0.5d0) ) * sin(lonA-lonC) / ( - cos(lonA) ) &
    &         ) )
  else
    tanlonM = ( cos(latA) * sin(lonA) + cos(latC) * sin(lonC) ) / tanlonM_denomi
    lonM1 = atan( tanlonM ) ! -pi/2 < lonM < pi/2
    if ( lonM1 >= 0.d0 ) then
      lonM2 = lonM1 - pi_r8
    else
      lonM2 = lonM1 + pi_r8
    end if
    coslonM = 1.d0 / sqrt( 1.d0 + tanlonM**2 )
    ! or coslonM2 = - coslonM1

    ! -- from 3) as stated above
    !  cos(latM) = cos(latC) * sin(dist/2)/sin(dist) * sin(lonA-lonC)/sin(lonA-lonM)
    !                                                  ... 5)
    ! -- double-angle formula
    !  sin(dist) = 2 * sin(dist/2) * cos(dist/2)       ... 6)
    ! -- angle sum and difference identities
    !  sin(lonA-lonM) = sin(lonA)*cos(lonM) - cos(lonA)*sin(lonM)
    !                 = cos(lonM) * ( sin(lonA) - cos(lonA)*tan(lonM) )
    !                                                  ... 7)
    ! -- from 5), 6), 7)
    !  cos(latM) = cos(latC) / ( 2*cos(dist/2) ) * sin(lonA-lonC)
    !              / ( cos(lonM) * ( sin(lonA) - cos(lonA)*tan(lonM) ) )
    !                                                  ... 8)
    coslatM = max( -1.d0, min( 1.d0, &
    &           cos(latC) / ( 2.d0 * cos(dist*0.5d0) ) * sin(lonA-lonC) &
    &           / ( coslonM * ( sin(lonA) - cos(lonA) * tanlonM ) ) &
    &         ) )
  end if

  latM = acos( coslatM ) ! 0 <= acos(x) <= pi
  if ( abs(latM) > 0.5d0 * pi_r8 ) then
    latM = latM - pi_r8
  end if

  if (     ( latA+latC > 0.d0 .and. latM > 0.d0 )           &
  &   .or. ( latA+latC < 0.d0 .and. latM < 0.d0 )           &
  &   .or. (      ( latA*latC > 0.d0 )                      &
  &         .and. (     ( latA <= latM .and. latM <= latC ) &
  &                .or. ( latC <= latM .and. latM <= latA )  ) ) ) then
    lonM = lonM1
  else
    latM = -latM
    lonM = lonM2
  end if

  if ( latM < 0 ) then
    if ( lonM >= 0.d0 ) then
      lonM = lonM - pi_r8
    else
      lonM = lonM + pi_r8
    end if
  end if

!write(6,'(3F12.6)') (/ lonA,latA /) *180 /pi_r8, -200.d0
!write(6,'(3F12.6)') (/ lonM,latM /) *180 /pi_r8, 0.d0
!write(6,'(3F12.6)') (/ lonC,latC /) *180 /pi_r8, 200.d0
  return
end subroutine SatMidpoint
