module params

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
use grid, only: nzm

implicit none

!   Constants:

real(RR), parameter :: cp = 1004.             ! Specific heat of air, J/kg/K
real(RR), parameter :: ggr = 9.81             ! Gravity acceleration, m/s2
real(RR), parameter :: lcond = 2.5104e+06     ! Latent heat of condensation, J/kg
real(RR), parameter :: lfus = 0.3336e+06      ! Latent heat of fusion, J/kg
real(RR), parameter :: lsub = 2.8440e+06      ! Latent heat of sublimation, J/kg
real(RR), parameter :: rv = 461.              ! Gas constant for water vapor, J/kg/K
real(RR), parameter :: rgas = 287.            ! Gas constant for dry air, J/kg/K
real(RR), parameter :: diffelq = 2.21e-05     ! Diffusivity of water vapor, m2/s
real(RR), parameter :: therco = 2.40e-02      ! Thermal conductivity of air, J/m/s/K
real(RR), parameter :: muelq = 1.717e-05      ! Dynamic viscosity of air

real(RR), parameter :: fac_cond = lcond/cp 
real(RR), parameter :: fac_fus = lfus/cp
real(RR), parameter :: fac_sub = lsub/cp


!  Variables:

            
real(RR)  pres0      ! Reference surface pressure, Pa
real(RR)  ug         ! Velocity of the Domain's drift in x direction
real(RR)  vg         ! Velocity of the Domain's drift in y direction
real(RR)  fcor       ! Coriolis parameter
real(RR)  fcorz      ! Vertical Coriolis parameter
real(RR)  pi         ! 3.1415...

real(RR) longitude0  ! latitude of the domain's center 
real(RR) latitude0   ! longitude of the domain's center 
real(RR) coszrs      ! solar zenith angle


!  Surface stuff:  

real(RR)   tabs_s   ! surface temperature,K
real(RR)   fluxt0   ! surface sensible flux, Km/s
real(RR)   fluxq0   ! surface latent flux, m/s
real(RR)   tau0     ! surface stress, m2/s2
real(RR)   z0       ! roughness length
real(RR)   soil_wetness ! wetness coeff for soil (from 0 to 1.)
real(RR)   epsv     ! Rv/Ra = 0.61 or =0. if dosmoke=.true.
integer ocean_type  ! type of SST forcing
 
!  Large-scale stuff

real(RR)  timelargescale ! time to start large-scale forcing
real(RR)  tauls     ! nudging-to-large-scaler-profile time-scale

real(RR) uhl        ! current large-scale velocity in x near sfc
real(RR) vhl        ! current large-scale velocity in y near sfc
real(RR)   taux0    ! surface stress in x, m2/s2
real(RR)   tauy0    ! surface stress in y, m2/s2

 common /vars_parms1/ pres0,ug,vg,pi,fcor,fcorz,coszrs,longitude0,latitude0
 common /vars_parms2/ tabs_s,fluxt0,fluxq0,tau0,z0,soil_wetness,epsv,ocean_type
 common /vars_parms3/ timelargescale,tauls,uhl,vhl,taux0,tauy0

!$OMP THREADPRIVATE (/vars_parms1/,/vars_parms2/,/vars_parms3/)  

end module params
