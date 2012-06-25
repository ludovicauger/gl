subroutine predict_psd(iwc,tk,Dcm,d_dia_froz,nd,dens)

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
! This routine uses the second moment and temperature to predict the
! ice PSD.
! The moment relations use the 2 nd moment as a reference moment.If
! IWC is computed using a different moment then the second moment 
! needs to be estimated first.
! (To avoid this step the moment relations could be found for a different
! reference moment - requires reanalysis of the original data)
! See 'Parametrization of ice particle size
! distributions for mid-latitude stratiform cloud' by Field et al.
! for more details (submitted to QJRMS August 2004)

! d_dia_froz and nd are variables required by create_tables_spectra and 
! calculated by set_spectra, so if I am using this subroutine instead of
! set_spectra for snow then I will need to calculate them as well.
! Current Code Owner: SAF NWP

! History:
! Version   Date        Comment
! -------   ----        -------
!           04/09/2008   transferred to fcm (Amy Doherty)

! Input 
! tk in K
! iwc in g/m3
! x, y [refactor and exponent in mass-size relation m=xD^y
! for the UM x = 0.069, y = 2.0 (SI units)

! Output
! Dcm - particle size in centimeters
! nd - size distribution
! d_dia_froz - the increment from one diameter to the next

use parkind1, only: jprb, jpim
use mod_mie,  only: n_dia

implicit none

real (kind=jprb), intent(in) :: iwc
real (kind=jprb), intent(in) :: tk

integer (kind=jpim), intent(in)     :: dens

real (kind=jprb), intent(out)       :: Dcm (n_dia)
real (kind=jprb), intent(out)       :: nd (n_dia)
real (kind=jprb), intent(out) :: d_dia_froz

!INTF_END

! local variables

real    (kind=jprb) :: D (n_dia)
real    (kind=jprb) :: dN_dD (n_dia)
real    (kind=jprb) :: xx (n_dia)
real    (kind=jprb) :: phi (n_dia)
real    (kind=jprb) :: tc, x, y, iwcsi, loga_, M3
real    (kind=jprb) :: My, M2, a_, b_
real    (kind=jprb) :: a1, a2, a3, a4, a5, a6, a7, a8, a9, a10
real    (kind=jprb) :: b1, b2, b3, b4, b5, b6, b7, b8, b9, b10
integer (kind=jpim) :: n, i

!----------------------------------------
! end of header

if (dens ==1) then
  ! set x and y to be values used in UM
  x = 0.069_jprb
  y = 2.0_jprb
else if (dens == 3) then
  ! set x and y to values used in Brown and Francis
  x = 0.067_jprb
  y = 1.9_jprb
else
  ! nothing else valid at present, Jones cannot be used
  print *,'error in density selection'
  stop
end if

! define constants for moment relations based on second moment as reference
!----------------------------------------------------------
a1=5.065339_jprb
a2=-0.062659_jprb
a3=-3.032362_jprb
a4=0.029469_jprb
a5=-0.000285_jprb
a6=0.31255_jprb
a7=0.000204_jprb
a8=0.003199_jprb
a9=0.0_jprb
a10=-0.015952_jprb

b1=0.476221_jprb
b2=-0.015896_jprb
b3=0.165977_jprb
b4=0.007468_jprb
b5=-0.000141_jprb
b6=0.060366_jprb
b7=0.000079_jprb
b8=0.000594_jprb
b9=0.0_jprb
b10=-0.003577_jprb

! check in cloud temperature
!----------------------------------
! first change from Kelvin to degress C

tc = tk - 273.0

if (tc.gt.0) then
  write(*,*) 'in-cloud temperature was too warm (>0C)', tc, tk
  stop
endif
!if (tc.lt.-60) then
!  write(*,*) 'Warning: in-cloud temperature colder than included in original data'
!endif

!------------------------------------

! Calculate second moment
iwcsi = iwc/1E3_jprb !kg/m3
My = iwcsi/x      !yth moment

! Use moment relations to get the other moment required for predicting PSD
M2 = My         ! Default for UM y=2 (do not need to do inversion in 
                !following if-block to avoid slight error introduced by plane fitting)

if (y.ne.2) then
  n = y
  loga_ = a1+a2*tc+a3*n+a4*tc*n+a5*tc**2+a6*n**2+a7*tc**2*n+a8*tc*n**2+a9*tc**3+a10*n**3
  a_ = 10**loga_
  b_ = b1+b2*tc+b3*n+b4*tc*n+b5*tc**2+b6*n**2+b7*tc**2*n+b8*tc*n**2+b9*tc**3+b10*n**3
  M2 = (My/a_)**(1.0_jprb/b_)
endif
  
! check M2 range (1E-5 to 3E-2 m-1)

if (M2.lt.0.0) then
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
n=3
loga_=a1+a2*tc+a3*n+a4*tc*n+a5*tc**2+a6*n**2+a7*tc**2*n+a8*tc*n**2+a9*tc**3+a10*n**3
a_=10**loga_
b_=b1+b2*tc+b3*n+b4*tc*n+b5*tc**2+b6*n**2+b7*tc**2*n+b8*tc*n**2+b9*tc**3+b10*n**3
M3=a_*M2**b_


!xx=(findgen(500)+1)/40. !dimensionless size

do i = 1,n_dia

  !  xx(i) = i/40.0
  xx(i) = i/8.0_jprb

  phi(i)=490.6_jprb*exp(-20.78_jprb*xx(i))+17.46_jprb*xx(i)**0.6357_jprb*exp(-3.29_jprb*xx(i)) !universal distribution

  !;;scale universal psd;;;;;
  !  write(*,*) 'xx',xx(i)
  !  write(*,*) 'm2',m2
  !  write(*,*) 'm3',m3
  !  write(*,*) 'i',i
  D(i)=1e6_jprb*xx(i)*(m3/m2) !particle sizes in microns
  Dcm(i)=1e2_jprb*xx(i)*(m3/m2) !particle sizes in cm to match rest of code
  !create_tables_lib and spectra
  !write(*,*) 'calculated D',D(i)
  dN_dD(i)=phi(i)*m2**4/m3**3 !psd m^-4

enddo

!  write(*,*) 'end of do loop'
d_dia_froz = Dcm(5) - Dcm(4)
!  write(*,*) 'd_dia_froz cal'

!nd = dN_dD*d_dia_froz*1E-8
!write(*,*) 'nd in predict_psd', nd
nd = dN_dD*1E-8_jprb ! convert from m^-4 to cm^-4

end subroutine predict_psd
