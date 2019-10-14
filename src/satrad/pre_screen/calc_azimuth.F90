! Calculates the azimuth between the spacecraft and the observation.
!
! 21 Aug. 2013  Masahiro Kazumori (original code inside get_satinfo.F90)
! 20 May  2014  Peter Lean (extracted into separate function)

function calc_azimuth(lat,lon,latS,lonS) result(azm)

  use parkind1  ,only : JPIM     ,JPRD
  implicit none

#include "distance_between.h"

  real(JPRD),intent(in)  :: lat
  real(JPRD),intent(in)  :: lon
  real(JPRD),intent(in)  :: latS
  real(JPRD),intent(in)  :: lonS
  real(JPRD) :: azm

  real(JPRD) :: distOS
  real(JPRD) :: azmsin
  real(JPRD) :: azmcos
  real(JPRD) :: rad2deg
  real(JPRD) :: pi_r8=3.14159265359

  logical,parameter :: lradians=.true.

  rad2deg = 180.d0 / pi_r8

  ! -- recalculate
  distOS = distance_between(lat,lon,latS,lonS,lradians)

  ! -- law of sines
  ! sin(distNS)/sin(NOS) = sin(distOS)/sin(ONS)
  !  NOS = azimuth angle
  !  ONS = lonO - lonS
  !  sin(distNS) = sin(pi/2-latS)
  !              = cos(latS)
  azmsin = cos(latS) / sin(distOS) * sin(lon-lonS)
  azmsin = max( -1.d0, min( 1.d0, azmsin ) )
  azmsin = asin(azmsin) ! -pi/2 <= asin <= pi/2

  ! -- law of cosines
  ! cos(distNS) = cos(distNO)*cos(distOS) + sin(distNO)*sin(distOS)*cos(NOS)
  azmcos = ( sin(latS) - sin(lat)*cos(distOS) ) / ( cos(lat)*sin(distOS) )
  azmcos = max( -1.d0, min( 1.d0, azmcos ) )
  azmcos = acos(azmcos) ! 0 <= acos <= pi
  if ( azmsin>0 ) azmcos = - azmcos

  azm = azmcos

  !! -pi < azm <= pi
  if ( azm >= pi_r8 ) azm = azm - 2.d0*pi_r8
  if ( azm < -pi_r8 ) azm = azm + 2.d0*pi_r8

  ! 0 <= azm < 2*pi
  !if ( azm > 2.d0*pi_r8 ) azm =  azm - 2.d0*pi_r8
  !if ( azm == 2.d0*pi_r8 ) azm = 0.d0
  !if ( azm <  0 )          azm = azm + 2.d0*pi_r8

  azm = azm * rad2deg

  ! Ensure azimuth angle is in range 0-360, to make it easy to pass through bufr fields
  azm = modulo(azm,360.0_JPRD)

  return

end function calc_azimuth
