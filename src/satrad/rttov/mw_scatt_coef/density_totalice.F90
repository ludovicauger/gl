function density_totalice (Dinmeters, dens)

! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2010, EUMETSAT, All Rights Reserved.


! Calculates the permittivity of ice
!*  Hufford (1991), Mishima et al. (1983) modified by Maetzler and Wegmueller (1987)

! Current Code Owner: SAF NWP

! History:
! Version   Date        Comment
! -------   ----        -------
!           04/2010     extracted from create_tables_spectra (Alan Geer)

use parkind1, only: jprb, jpim

implicit none
	
real (kind=jprb),    intent ( in) :: Dinmeters
integer (kind=jpim), intent ( in) :: dens
real (kind=jprb)                  :: density_totalice

! Density treatment is selected by user in mie_table_generation.ksh
! 3 options are offered: 
! 1:density = 0.132*D-1,   2:density = 8.74E-4*exp(-0.625D2) + 4.5E-5,   3:density = 0.035*D-1.1

! The formulae are in SI units, then translate to g/cm3 by dividing by 1000
if (dens == 1) then
  density_totalice = (0.132_jprb/Dinmeters)/1000.0_jprb
else if (dens ==2) then
  density_totalice = (0.000874_jprb*exp(-0.625_jprb*(Dinmeters*Dinmeters)) + 0.000045_jprb)/1000.0_jprb
else if (dens ==3) then
  density_totalice = (0.035_jprb/(Dinmeters**1.1_jprb))/1000.0_jprb
end if
! put in upper limit so density cannot be > 1.0
if (density_totalice > 0.92_jprb) then
  density_totalice = 0.92_jprb
end if
		
return
end function density_totalice
