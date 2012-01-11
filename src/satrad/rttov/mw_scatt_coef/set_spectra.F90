subroutine set_spectra (i_type, lwc, temp, dia_froz, d_dia_froz, nd, psd, ll_dsd, dens, regime)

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

! calls subroutines to calculate the marshall palmer and modified gamma size distributions 

! We want to use Paul field's size distribution with a variable density for new total ice hydrometeor type.
! Field et al 2005.

! In many (but not all) cases, the size distribution is not a function of lwc or temp, so the computation
! could be "hoisted" out of the lwc and temp loops. However, it does not take long to run
! and centralising everything here makes it much much easier to understand what's going on (and it's
! thread safe)  

! Current Code Owner: SAF NWP

! History:
! Version   Date        Comment
! -------   ----        -------
!           04/09/2008   transferred to fcm (Amy Doherty)
!           12/03/2010  Put all size distributions here (Alan Geer)

use parkind1, only: jprb, jpim, jplm
use mod_mie,  only: n_type, n_lwc, n_dia, mue, density_liq, n0_fac, d_min, d_max, &
               & onethird, gm32gcm3, pi, get_lwc, i_rain, i_snow, i_graupel, &
               & i_aggregate, i_clw, i_ciw, i_totalice  

implicit none

!* common variables
integer (kind=jpim), intent ( in) :: i_type
real (kind=jprb),    intent ( in) :: lwc, temp
real (kind=jprb),    intent (out) :: d_dia_froz
real (kind=jprb),    intent (out) :: dia_froz(n_dia)
real (kind=jprb),    intent (out) :: nd(n_dia) 
integer (kind=jpim), intent ( in) :: psd
logical (kind=jplm), intent ( in) :: ll_dsd
integer (kind=jpim), intent ( in) :: dens
character,           intent ( in) :: regime

!INTF_END

!* local variables
real     (kind=jprb):: lwc_int, lwc_fac, n0, d0, lambda, dia_melt, nr
integer  (kind=jpim):: i_scale, i_dia

#include "predict_psd.intfb.h"
#include "predict_psd_f07.intfb.h"
#include "gamma_dsd.intfb.h"
#include "mod_gamma_dsd.intfb.h"

!* increments
d_dia_froz = (d_max (i_type) - d_min (i_type)) / n_dia

lwc_fac = 1.0

if (i_type == i_totalice .and. psd == 3) then

  call predict_psd(lwc, temp, dia_froz, d_dia_froz, nd, dens)

else if (i_type == i_totalice .and. psd == 4) then

  call predict_psd_f07(lwc, temp, dia_froz, d_dia_froz, nd, dens, regime)

else

  if (i_type == i_rain .or. i_type == i_snow .or. i_type == i_graupel .or. &
        & i_type == i_aggregate .or. (i_type == i_totalice .and. psd == 2)) then 

    call gamma_dsd (i_type, temp, lwc, mue (i_type), density_liq (i_type), n0_fac (i_type), ll_dsd, n0, d0, lambda)

  end if

  do i_scale = 1, 2

    lwc_int = 0.0_jprb

    do i_dia = 1, n_dia

      dia_froz (i_dia) = d_min (i_type) + (i_dia - 1) * d_dia_froz

      if (i_type == i_rain .or. i_type == i_snow .or. i_type == i_graupel .or. &
        & i_type == i_aggregate .or. (i_type == i_totalice .and. psd == 2)) then 

        ! Marshall Palmer
        nd(i_dia)=lwc_fac*n0*(dia_froz(i_dia)**mue(i_type))/exp(lambda*dia_froz(i_dia))

      else if (i_type == i_clw .or. i_type == i_ciw .or. (i_type == i_totalice .and. psd == 1)) then

        ! Modified gamma
        dia_melt = dia_froz (i_dia) * density_liq (i_type) ** onethird
        call mod_gamma_dsd (lwc, dia_melt, nr)
        nd (i_dia) = lwc_fac * nr 

      end if    

      lwc_int=lwc_int+pi/6.0_jprb*nd(i_dia)*density_liq(i_type)*dia_froz(i_dia)**3.0_jprb*d_dia_froz

    end do

    lwc_fac = gm32gcm3 * lwc / lwc_int 

  end do

endif

return
end subroutine set_spectra
