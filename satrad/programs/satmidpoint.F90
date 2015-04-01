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
subroutine SatMidpoint(latA,lonA,latC,lonC,latM,lonM)
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  implicit none

  real(JPRB),intent(in)  :: latA, lonA ! radian
  real(JPRB),intent(in)  :: latC, lonC
  real(JPRB),intent(out) :: latM, lonM ! midpoint

  REAL     (KIND=JPRB)  :: PI_R8=3.14159265359
  real(JPRB),parameter :: minimum_diff = 1.d-8
  real(JPRB) :: tanlonM, coslonM, coslatM
  real(JPRB) :: tanlonM_denomi
  real(JPRB) :: dist
  real(JPRB) :: lonM1, lonM2
  logical,parameter :: lradians=.true.

#include "distance_between.h"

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
