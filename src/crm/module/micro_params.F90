module micro_params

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

!  Microphysics stuff:

! Densities of hydrometeors

real(RR), parameter :: rhor = 1000. ! Density of water, kg/m3
real(RR), parameter :: rhos = 100.  ! Density of snow, kg/m3
real(RR), parameter :: rhog = 400.  ! Density of graupel, kg/m3
!real(RR), parameter :: rhog = 917.  ! hail - Lin 1983    

! Temperatures limits for various hydrometeors

!real(RR), parameter :: tbgmin = 258.16    ! Minimum temperature for cloud water., K
real(RR), parameter :: tbgmin = 253.16    ! Minimum temperature for cloud water., K
real(RR), parameter :: tbgmax = 273.16    ! Maximum temperature for cloud ice, K
real(RR), parameter :: tprmin = 268.16    ! Minimum temperature for rain, K
real(RR), parameter :: tprmax = 283.16    ! Maximum temperature for snow+graupel, K
real(RR), parameter :: tgrmin = 223.16    ! Minimum temperature for snow, K
real(RR), parameter :: tgrmax = 283.16    ! Maximum temperature for graupel, K

! Terminal velocity coefficients

real(RR), parameter :: a_rain = 842. ! Coeff.for rain term vel 
real(RR), parameter :: b_rain = 0.8  ! Fall speed exponent for rain
real(RR), parameter :: a_snow = 4.84 ! Coeff.for snow term vel
real(RR), parameter :: b_snow = 0.25 ! Fall speed exponent for snow
!real(RR), parameter :: a_grau = 40.7! Krueger (1994) ! Coef. for graupel term vel
real(RR), parameter :: a_grau = 94.5 ! Lin (1983) (rhog=400)
!real(RR), parameter :: a_grau = 127.94! Lin (1983) (rhog=917)
real(RR), parameter :: b_grau = 0.5  ! Fall speed exponent for graupel

! Autoconversion

real(RR), parameter :: qcw0 = 1.e-3      ! Threshold for water autoconversion, g/g  
real(RR), parameter :: qci0 = 3.e-5     ! Threshold for ice autoconversion, g/g
real(RR), parameter :: alphaelq = 1.e-3  ! autoconversion of cloud water rate coef
real(RR), parameter :: betaelq = 1.e-3   ! autoconversion of cloud ice rate coef

! Accretion

real(RR), parameter :: erccoef = 1.0   ! Rain/Cloud water collection efficiency
real(RR), parameter :: esccoef = 1.0   ! Snow/Cloud water collection efficiency
real(RR), parameter :: esicoef = 0.1   ! Snow/cloud ice collection efficiency
real(RR), parameter :: egccoef = 1.0   ! Graupel/Cloud water collection efficiency
real(RR), parameter :: egicoef = 0.1   ! Graupel/Cloud ice collection efficiency

! Interseption parameters for exponential size spectra

real(RR), parameter :: nzeror = 8.e6   ! Intercept coeff. for rain  
real(RR), parameter :: nzeros = 3.e6   ! Intersept coeff. for snow
real(RR), parameter :: nzerog = 4.e6   ! Intersept coeff. for graupel
!real(RR), parameter :: nzerog = 4.e4   ! hail - Lin 1993 

real(RR), parameter :: qp_threshold = 1.e-8 ! minimal rain/snow water content


! Misc. microphysics variables

real(4) gam3       ! Gamma function of 3
real(4) gams1      ! Gamma function of (3 + b_snow)
real(4) gams2      ! Gamma function of (5 + b_snow)/2
real(4) gams3      ! Gamma function of (4 + b_snow)
real(4) gamg1      ! Gamma function of (3 + b_grau)
real(4) gamg2      ! Gamma function of (5 + b_grau)/2
real(4) gamg3      ! Gamma function of (4 + b_grau)
real(4) gamr1      ! Gamma function of (3 + b_rain)
real(4) gamr2      ! Gamma function of (5 + b_rain)/2
real(4) gamr3      ! Gamma function of (4 + b_rain)
      
real(RR) accrsc(nzm),accrsi(nzm),accrrc(nzm),coefice(nzm)
real(RR) accrgc(nzm),accrgi(nzm)
real(RR) evaps1(nzm),evaps2(nzm),evapr1(nzm),evapr2(nzm)
real(RR) evapg1(nzm),evapg2(nzm)
            
real(RR) a_bg, a_pr, a_gr 

 common /vars_micro_par1/ accrsc,accrsi,accrrc,accrgc,accrgi,coefice
 common /vars_micro_par2/ evaps1,evaps2,evapr1,evapr2,evapg1,evapg2
 common /vars_micro_par3/ a_bg, a_pr, a_gr
 common /vars_micro_par4/ gam3,gams1,gams2,gams3,gamg1,gamg2,gamg3
 common /vars_micro_par5/ gamr1,gamr2,gamr3

!$OMP  THREADPRIVATE (/vars_micro_par1/,/vars_micro_par2/,/vars_micro_par3/)
!$OMP  THREADPRIVATE (/vars_micro_par4/,/vars_micro_par5/)

end module micro_params
