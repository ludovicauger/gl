module cam_rad_parameterizations

!************* LICENSE START *****************
!
! Copyright 2015 Marat Khairoutdinov 
! School of Marine & Atmospheric Sciences
! Stony Brook University
! This software is distributed under the terms of
! the Apache License version 2.0.
!
!************** LICENSE END ******************

use real_size
!  use shr_orb_mod
  !
  ! CAM 3.0 parameterizations related to radiation
  !
  implicit none
  private
  
  real(RR), parameter :: tmelt = 273.16  ! specify melting temperature
  !       Tabulated values of re(T) in the temperature interval
  !       180 K -- 274 K; hexagonal columns assumed
  !
  real(RR), parameter :: iceSizeTableMinTemp = 180. 
  real(RR), dimension(95), parameter :: &
    retab = (/ 5.92779, 6.26422, 6.61973, 6.99539, 7.39234,&
        7.81177, 8.25496, 8.72323, 9.21800, 9.74075, 10.2930,&
        10.8765, 11.4929, 12.1440, 12.8317, 13.5581, 14.2319, &
        15.0351, 15.8799, 16.7674, 17.6986, 18.6744, 19.6955,&
        20.7623, 21.8757, 23.0364, 24.2452, 25.5034, 26.8125,&
        27.7895, 28.6450, 29.4167, 30.1088, 30.7306, 31.2943, &
        31.8151, 32.3077, 32.7870, 33.2657, 33.7540, 34.2601, &
        34.7892, 35.3442, 35.9255, 36.5316, 37.1602, 37.8078,&
        38.4720, 39.1508, 39.8442, 40.5552, 41.2912, 42.0635,&
        42.8876, 43.7863, 44.7853, 45.9170, 47.2165, 48.7221,&
        50.4710, 52.4980, 54.8315, 57.4898, 60.4785, 63.7898,&
        65.5604, 71.2885, 75.4113, 79.7368, 84.2351, 88.8833,&
        93.6658, 98.5739, 103.603, 108.752, 114.025, 119.424, &
        124.954, 130.630, 136.457, 142.446, 148.608, 154.956,&
        161.503, 168.262, 175.248, 182.473, 189.952, 197.699,&
        205.728, 214.055, 222.694, 231.661, 240.971, 250.639 /)


  public :: computeRe_Liquid, computeRe_Ice

contains
  !-----------------------------------------------------------------------
  elemental real(RR) function computeRe_Liquid(temperature, landfrac, icefrac, snowh) &
     result(rel)
    real(RR),           intent(in) :: temperature, landfrac
    real(RR), optional, intent(in) :: icefrac, snowh  ! Snow depth over land, water equivalent (m)

    real(RR), parameter ::  rliqland  =  8.0, & ! liquid drop size if over land
                        rliqocean = 14.0, & ! liquid drop size if over ocean
                        rliqice   = 14.0    ! liquid drop size if over sea ice
 
    ! jrm Reworked effective radius algorithm
    ! Start with temperature-dependent value appropriate for continental air
    rel = rliqland + (rliqocean - rliqland) * min(1.0, max(0.0, (tmelt - temperature) * 0.05))
    
    if(present(snowh)) & ! Modify for snow depth over land
      rel = rel + (rliqocean - rel) * min(1.0, max(0.0, snowh*10.))
      
    ! Ramp between polluted value over land to clean value over ocean.
    rel = rel + (rliqocean-rel) * min(1.0, max(0.0, 1.0 - landfrac))
    
    if(present(icefrac)) & ! Ramp between the resultant value and a sea ice value in the presence of ice.
      rel = rel + (rliqice-rel) * min(1.0, max(0.0, icefrac))

  end function computeRe_Liquid
  !-----------------------------------------------------------------------
  elemental real(RR) function computeRe_Ice(temperature) result(rei) 
    real(RR),           intent(in) :: temperature
  
    real(RR)    :: fraction
    integer :: index
    !
    !
    index = int(temperature - (iceSizeTableMinTemp - 1.))
    index = min(max(index, 1), 94)
    fraction = temperature - int(temperature)
    rei = retab(index) * (1. - fraction) + retab(index+1) * fraction
  end function computeRe_Ice
  !-----------------------------------------------------------------------
end module cam_rad_parameterizations
