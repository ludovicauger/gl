subroutine predict_psd_f07(iwc,tk,Dcm,d_dia_froz,nd,dens,regime)

! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2002, EUMETSAT, All Rights Reserved.

! Subroutine copied from Paul fields pvwave code compute_psd.pro
! fortran code obtained here 
! http://www.mmm.ucar.edu/people/field/files/web/Refereed%20publications.html
! This routine uses the second moment and temperature to predict the
! ice PSD.
! The moment relations use the 2 nd moment as a reference moment.If
! IWC is computed using a different moment then the second moment 
! needs to be estimated first.
! Subroutine predict_mom07.f90 below carries out this step.
! See 'Snow size distribution parameterization for midlatitude and 
! tropical ice clouds' by Field et al JAS2007

! nd are variables required by create_tables_spectra and 
! calculated by set_spectra

! Current Code Owner: SAF NWP

! History:
! Version   Date        Comment
! -------   ----        -------
!           04/09/2008   transferred to fcm (Amy Doherty)
!           15/01/2009   updated to Field et al 2007 version (Amy Doherty)

! Input 
! tk in K
! iwc in g/m3
! x, y prefactor and exponent in mass-size relation m=xD^y
! for the UM x = 0.069, y = 2.0 (SI units)
! regime: 'T' for tropical, 'M' for midlatitude

! Output
! Dcm - particle size in centimeters
! nd - size distribution
! d_dia_froz - the increment from one diameter to the next

use parkind1, only: jprb, jpim
use mod_mie, only:  n_dia

implicit none

real     (kind=jprb), intent(in) :: iwc
real     (kind=jprb), intent(in) :: tk
integer  (kind=jpim), intent(in) :: dens
character, intent(in) :: regime

real (kind=jprb),  intent(out)       :: Dcm (n_dia)
real (kind=jprb),  intent(out)       :: nd (n_dia)
real (kind=jprb),  intent(out)       :: d_dia_froz

!INTF_END

#include "predict_mom07.intfb.h"

! local variables

real     (kind=jprb) :: D (n_dia)
real     (kind=jprb) :: dN_dD (n_dia)
real     (kind=jprb) :: xx (n_dia)
real     (kind=jprb) :: phi (n_dia)
real     (kind=jprb) :: tc, x, y, iwcsi, m3
real     (kind=jprb) :: My, M2, n
integer  (kind=jpim) :: i

!----------------------------------------
! end of header

if (dens == 1) then
  ! set x and y to be values used in UM
  x = 0.069
  y = 2.0
else if (dens == 3) then
  ! set x and y to be the values from Brown and Francis
  x = 0.067
  y = 1.9
else
  write(*,*) 'Invalid density treatment selected for use with Field PSD'
  stop
end if

! define constants for moment relations based on second moment as reference
!----------------------------------------------------------
!a1=5.065339
!a2=-0.062659
!a3=-3.032362
!a4=0.029469
!a5=-0.000285
!a6=0.31255
!a7=0.000204
!a8=0.003199
!a9=0.0
!a10=-0.015952
!
!b1=0.476221
!b2=-0.015896
!b3=0.165977
!b4=0.007468
!b5=-0.000141
!b6=0.060366
!b7=0.000079
!b8=0.000594
!b9=0.0
!b10=-0.003577
!
! check in cloud temperature
!----------------------------------
! first change from Kelvin to degress C

tc = tk - 273.0_jprb

if (tc.gt.0) then
  write(*,*) 'in-cloud temperature was too warm (>0C)', tc, tk
  stop
endif
if (tc.lt.-70.0_jprb) then
  write(*,*) 'Warning: in-cloud temperature colder than included in original data'
endif

!------------------------------------

! Calculate second moment
iwcsi = iwc/1E3_jprb   !kg/m3
My = iwcsi/x           !yth moment

! Use moment relations to get the other moment required for predicting PSD
M2 = My         ! Default for UM y=2 (do not need to do inversion in 
                !following if-block to avoid slight error introduced by plane fitting)

if (y.ne.2.0_jprb) then
  m2 = -9999.0_jprb
  call predict_mom07(m2,tc,y,My)
endif
  
! check M2 range (1E-5 to 3E-2 m-1)

if (M2.lt.0.0_jprb) then
  write(*,*) 'Negative M2'
  stop
endif

!if (m2.lt.1E-5) then
!  write(*,*)'Warning: M2 outside of range encountered in original data - too small', M2
!endif
!if (m2.gt.3e-2) then
!  write(*,*)'Warning: M2 outside of range encountered in original data - too large', M2
!endif

! Use 2nd and third moment to predict PSD
n=3.0_jprb
call predict_mom07(m2,tc,n,m3)

!xx=(findgen(500)+1)/40. !dimensionless size

!define universal psd
do i = 1,n_dia

  !  xx(i) = i/40.0
  xx(i) = i/8.0_jprb
  if (regime.eq.'T') then
    phi(i)=152.0_jprb*exp(-12.4_jprb*xx(i))+3.28_jprb*xx(i)**(-0.78_jprb)*exp(-1.94_jprb*xx(i))
  endif

  if (regime.eq.'M') then
    phi(i)=141.0_jprb*exp(-16.8_jprb*xx(i))+102.0_jprb*xx(i)**(2.07_jprb)*exp(-4.82_jprb*xx(i))
  endif

  !;;scale universal psd;;;;;
  D(i)=1e6_jprb*xx(i)*(m3/m2) !particle sizes in microns
  Dcm(i)=1e2_jprb*xx(i)*(m3/m2) !particle sizes in cm to match rest of code
  dN_dD(i)=phi(i)*m2**4/m3**3 !psd m^-4

enddo

d_dia_froz = Dcm(5) - Dcm(4)

nd = dN_dD*1E-8_jprb ! convert from m^-4 to cm^-4

end subroutine predict_psd_f07
