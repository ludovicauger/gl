subroutine mie_one_wc ( lwc, temp, wavelength, f_ghz, i_type, psd, dens, regime, ll_melt, ll_dsd, &
  & ext, sct, asm, bsct)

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
!
!    Calculates scattering parameters for one particular water content, temperature, frequency and type.
!
!    This routine contains the bulk of computation in the Mie table generation code and needs to be
!    thread-safe.
!

! Current Code Owner: SAF NWP

! History:
! Version   Date        Comment
! -------   ----        -------
!           10/03/2010  extracted from create_tables_spectra 
!                       to aid parallelisation (Alan Geer)

use parkind1, only: jprb, jpim, jplm
use mod_mie,  only: n_dia, i_snow, i_graupel, i_aggregate, i_totalice, pi

implicit none

! Interface
real (kind=jprb),    intent (in   ) :: lwc, temp, wavelength, f_ghz
integer (kind=jpim), intent (in   ) :: i_type, psd, dens
character,           intent (in   ) :: regime
logical(kind=jplm),  intent (in   ) :: ll_melt
logical(kind=jplm),  intent (in   ) :: ll_dsd
real (kind=jprb),    intent (  out) :: ext, sct, asm, bsct
!INTF_END

! Local variables
real    (kind=jprb) :: d_dia_froz, dia_froz(n_dia), nd(n_dia) 
real    (kind=jprb) :: itgr, x, perm_re, perm_im
real (kind=jprb)    :: q_sct, q_ext, q_asm, q_bsct
integer (kind=jpim) :: i_dia
complex (kind=jprb) :: m, perm, perm_froz, perm_wat

!* Interface blocks
complex(kind=jprb) :: permittivity
#include "set_spectra.intfb.h"
#include "perm_water.intfb.h"
#include "perm_ice.intfb.h"
#include "melting_layer.intfb.h"
#include "mie_sphere.intfb.h"

! For total ice hydrometeor type need a density that is a function of particle radius
real (kind=jprb) :: Dinmeters

! Get size distribution -
call set_spectra (i_type, lwc, temp, dia_froz, d_dia_froz, nd, psd, ll_dsd, dens, regime)

ext   = 0.0_jprb
sct   = 0.0_jprb
asm   = 0.0_jprb
bsct  = 0.0_jprb

if (ll_melt .and. (i_type == i_snow .or. i_type == i_graupel .or. i_type == i_aggregate) ) then

  call perm_water (f_ghz, 273.0_jprb, perm_re, perm_im)
  perm_wat  = cmplx (perm_re, perm_im, jprb)

  call perm_ice   (f_ghz, 273.0_jprb, perm_re, perm_im)
  perm_froz = cmplx (perm_re, perm_im, jprb)

  call melting_layer (i_type, wavelength, nd, dia_froz, perm_wat, perm_froz, ext, sct, asm, bsct)

else 

  do i_dia = 1, n_dia       

    Dinmeters = dia_froz(i_dia)/100.0_jprb
    perm = permittivity(i_type, f_ghz, temp, Dinmeters, dens) 
    m = sqrt (perm)
    x = pi * dia_froz(i_dia) / wavelength
    call mie_sphere (x, m, q_sct, q_ext, q_asm, q_bsct) 

    itgr = pi / 4.0_jprb * nd (i_dia) * dia_froz (i_dia) ** 2.0_jprb * d_dia_froz

    ext  = ext  + q_ext         * itgr
    sct  = sct  + q_sct         * itgr
    asm  = asm  + q_asm * q_sct * itgr
    bsct = bsct + q_bsct        * itgr

  end do 

end if

if (sct > ext) sct = ext
if (sct > 0.0_jprb) asm = asm / sct
      
return
end subroutine mie_one_wc
