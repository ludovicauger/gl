! radiation_two_stream.f90 - Compute two-stream coefficients
!
! Copyright (C) 2014-2017 ECMWF
!
! Author:  Robin Hogan
! Email:   r.j.hogan@ecmwf.int
! License: see the COPYING file for details
!
! Modifications
!   2017-05-04  P Dueben/R Hogan  Use JPRD where double precision essential

module radiation_two_stream

  use parkind1, only : jprb, jprd

  implicit none

  ! Elsasser's factor: the effective factor by which the zenith
  ! optical depth needs to be multiplied to account for longwave
  ! transmission at all angles through the atmosphere.  Alternatively
  ! think of acos(1/lw_diffusivity) to be the effective zenith angle
  ! of longwave radiation.
  real(jprd), parameter :: LwDiffusivity = 1.66_jprd
!  real(jprd), parameter :: LwDiffusivity = 2.00

  ! The routines in this module can be called millions of times, so
  !calling Dr Hook for each one may be a significant overhead.
  !Uncomment the following to turn Dr Hook on.
!#define DO_DR_HOOK_TWO_STREAM

contains

#ifdef FAST_EXPONENTIAL
  !---------------------------------------------------------------------
  ! Fast exponential for negative arguments: a Pade approximant that
  ! doesn't go negative for negative arguments, applied to arg/8, and
  ! the result is then squared three times
  elemental function exp_fast(arg) result(e)
    real(jprd) :: arg, e
    e = 1.0_jprd / (1.0_jprd + arg*(-0.125_jprd &
         + arg*(0.0078125_jprd - 0.000325520833333333_jprd * arg)))
    e = e*e
    e = e*e
    e = e*e
  end function exp_fast
#else
#define exp_fast exp
#endif

  !---------------------------------------------------------------------
  ! Calculate the two-stream coefficients gamma1 and gamma2 for the
  ! longwave
  subroutine calc_two_stream_gammas_lw(n, imethod, ssa, g, &
       &                               gamma1, gamma2)

#ifdef DO_DR_HOOK_TWO_STREAM
    use yomhook, only : lhook, dr_hook
#endif

    integer, intent(in) :: n, imethod
    ! Sngle scattering albedo and asymmetry factor:
    real(jprb), intent(in),  dimension(:) :: ssa, g
    real(jprb), intent(out), dimension(:) :: gamma1, gamma2

    real(jprb) :: factor

    integer    :: j

#ifdef DO_DR_HOOK_TWO_STREAM
    real(jprb) :: hook_handle

    if (lhook) call dr_hook('radiation_two_stream:calc_two_stream_gammas_lw',0,hook_handle)
#endif

    ! Add test for "imethod" at some point...

    do j = 1, n
      ! Fu et al. (1997), Eq 2.9 and 2.10:
      !      gamma1(j) = LwDiffusivity * (1.0_jprb - 0.5_jprb*ssa(j) &
      !           &                    * (1.0_jprb + g(j)))
      !      gamma2(j) = LwDiffusivity * 0.5_jprb * ssa(j) &
      !           &                    * (1.0_jprb - g(j))
      ! Reduce number of multiplications
      factor = (LwDiffusivity * 0.5_jprb) * ssa(j)
      gamma1(j) = LwDiffusivity - factor*(1.0_jprb + g(j))
      gamma2(j) = factor * (1.0_jprb - g(j))
    end do

#ifdef DO_DR_HOOK_TWO_STREAM
    if (lhook) call dr_hook('radiation_two_stream:calc_two_stream_gammas_lw',1,hook_handle)
#endif

  end subroutine calc_two_stream_gammas_lw


  !---------------------------------------------------------------------
  ! Calculate the two-stream coefficients gamma1-gamma4 in the
  ! shortwave
  subroutine calc_two_stream_gammas_sw(n, method, mu0, ssa, g, &
       &                               gamma1, gamma2, gamma3)

#ifdef DO_DR_HOOK_TWO_STREAM
    use yomhook, only : lhook, dr_hook
#endif

    integer, intent(in) :: n, method
    ! Cosine of solar zenith angle, single scattering albedo and
    ! asymmetry factor:
    real(jprb), intent(in)                :: mu0
    real(jprb), intent(in),  dimension(:) :: ssa, g
    real(jprb), intent(out), dimension(:) :: gamma1, gamma2, gamma3

    real(jprb) :: factor

    integer    :: j

#ifdef DO_DR_HOOK_TWO_STREAM
    real(jprb) :: hook_handle

    if (lhook) call dr_hook('radiation_two_stream:calc_two_stream_gammas_sw',0,hook_handle)
#endif

    ! Add test for "method" at some point...

    ! Zdunkowski "PIFM" (Zdunkowski et al., 1980; Contributions to
    ! Atmospheric Physics 53, 147-66)
    do j = 1, n
      !      gamma1(j) = 2.0_jprb  - ssa(j) * (1.25_jprb + 0.75_jprb*g(j))
      !      gamma2(j) = 0.75_jprb *(ssa(j) * (1.0_jprb - g(j)))
      !      gamma3(j) = 0.5_jprb  - (0.75_jprb*mu0)*g(j)
      ! Optimized version:
      factor = 0.75_jprb*g(j)
      gamma1(j) = 2.0_jprb  - ssa(j) * (1.25_jprb + factor)
      gamma2(j) = ssa(j) * (0.75_jprb - factor)
      gamma3(j) = 0.5_jprb  - mu0*factor
    end do

#ifdef DO_DR_HOOK_TWO_STREAM
    if (lhook) call dr_hook('radiation_two_stream:calc_two_stream_gammas_sw',1,hook_handle)
#endif

  end subroutine calc_two_stream_gammas_sw


  !---------------------------------------------------------------------
  ! Compute the longwave reflectance and transmittance to diffuse
  ! radiation using the Meador & Weaver formulas, as well as the
  ! upward flux at the top and the downward flux at the base of the
  ! layer due to emission from within the layer assuming a linear
  ! variation of Planck function within the layer.
  subroutine calc_reflectance_transmittance_lw(n, &
       &    od, gamma1, gamma2, planck_top, planck_bottom, &
       &    R, T, source_up, source_dn)

#ifdef DO_DR_HOOK_TWO_STREAM
    use yomhook, only : lhook, dr_hook
#endif

    integer, intent(in) :: n

    ! Optical depth and single scattering albedo
    real(jprb), intent(in), dimension(n) :: od

    ! The two transfer coefficients from the two-stream
    ! differentiatial equations (computed by
    ! calc_two_stream_gammas_lw)
    real(jprb), intent(in), dimension(n) :: gamma1, gamma2

    ! The Planck terms (functions of temperature) at the top and
    ! bottom of the layer
    real(jprb), intent(in), dimension(n) :: planck_top, planck_bottom

    ! The diffuse reflectance and transmittance, i.e. the fraction of
    ! diffuse radiation incident on a layer from either top or bottom
    ! that is reflected back or transmitted through
    real(jprb), intent(out), dimension(n) :: R, T

    ! The upward emission at the top of the layer and the downward
    ! emission at its base, due to emission from within the layer
    real(jprb), intent(out), dimension(n) :: source_up, source_dn

    real(jprd) :: k, RT_factor
    real(jprd) :: exponential  ! = exp(-k*od)
    real(jprd) :: exponential2 ! = exp(-2*k*od)

    real(jprd) :: Z, Zup_top, Zup_bottom, Zdn_top, Zdn_bottom

    integer :: j

#ifdef DO_DR_HOOK_TWO_STREAM
    real(jprb) :: hook_handle

    if (lhook) call dr_hook('radiation_two_stream:calc_reflectance_transmittance_lw',0,hook_handle)
#endif

    do j = 1, n
      k = sqrt(max((gamma1(j) - gamma2(j)) * (gamma1(j) + gamma2(j)), &
           1.E-12_jprd)) ! Eq 18 of Meador & Weaver (1980)
      exponential = exp_fast(-k*od(j))
      exponential2 = exponential*exponential
      RT_factor = 1.0_jprd / (k + gamma1(j) + (k - gamma1(j))*exponential2)
      ! Meador & Weaver (1980) Eq. 25
      R(j) = gamma2(j) * (1.0_jprd - exponential2) * RT_factor
      ! Meador & Weaver (1980) Eq. 26
      T(j) = 2.0_jprd * k * exponential * RT_factor
      
      ! Compute upward and downward emission assuming the Planck
      ! function to vary linearly with optical depth within the layer
      ! (e.g. Wiscombe , JQSRT 1976).
      if (od(j) > 1.0e-8_jprd) then
        ! Toon et al. (JGR 1989) Eqs 26-27
        Z = (planck_bottom(j)-planck_top(j)) / (od(j)*(gamma1(j)+gamma2(j)))
        Zup_top      =  Z + planck_top(j)
        Zup_bottom   =  Z + planck_bottom(j)
        Zdn_top      = -Z + planck_top(j)
        Zdn_bottom   = -Z + planck_bottom(j)
        source_up(j) = Zup_top    - R(j) * Zdn_top    - T(j) * Zup_bottom
        source_dn(j) = Zdn_bottom - R(j) * Zup_bottom - T(j) * Zdn_top
      else
        source_up(j) = 0.0_jprb
        source_dn(j) = 0.0_jprb
      end if
    end do
    
#ifdef DO_DR_HOOK_TWO_STREAM
    if (lhook) call dr_hook('radiation_two_stream:calc_reflectance_transmittance_lw',1,hook_handle)
#endif
  
  end subroutine calc_reflectance_transmittance_lw
  

  !---------------------------------------------------------------------
  ! Compute the longwave transmittance to diffuse radiation in the
  ! no-scattering case, as well as the upward flux at the top and the
  ! downward flux at the base of the layer due to emission from within
  ! the layer assuming a linear variation of Planck function within
  ! the layer.
  subroutine calc_no_scattering_transmittance_lw(n, &
       &    od, planck_top, planck_bottom, T, source_up, source_dn)

#ifdef DO_DR_HOOK_TWO_STREAM
    use yomhook, only : lhook, dr_hook
#endif

    integer, intent(in) :: n

    ! Optical depth and single scattering albedo
    real(jprb), intent(in), dimension(n) :: od

    ! The Planck terms (functions of temperature) at the top and
    ! bottom of the layer
    real(jprb), intent(in), dimension(n) :: planck_top, planck_bottom

    ! The diffuse transmittance, i.e. the fraction of diffuse
    ! radiation incident on a layer from either top or bottom that is
    ! reflected back or transmitted through
    real(jprb), intent(out), dimension(n) :: T
    real(jprd), dimension(n) :: Tdouble

    ! The upward emission at the top of the layer and the downward
    ! emission at its base, due to emission from within the layer
    real(jprb), intent(out), dimension(n) :: source_up, source_dn

    real(jprd) :: Z, Zup_top, Zup_bottom, Zdn_top, Zdn_bottom !, planck_mean

    integer :: j

#ifdef DO_DR_HOOK_TWO_STREAM
    real(jprb) :: hook_handle

    if (lhook) call dr_hook('radiation_two_stream:calc_no_scattering_transmittance_lw',0,hook_handle)
#endif

    Tdouble = exp_fast(-LwDiffusivity*od)
    T = Tdouble
    do j = 1, n
      ! Compute upward and downward emission assuming the Planck
      ! function to vary linearly with optical depth within the layer
      ! (e.g. Wiscombe , JQSRT 1976).
      if (od(j) > 1.0e-8_jprb) then
        ! Simplified from calc_reflectance_transmittance_lw above
        Z = (planck_bottom(j)-planck_top(j)) / (od(j)*LwDiffusivity)
        Zup_top    =  Z + planck_top(j)
        Zup_bottom =  Z + planck_bottom(j)
        Zdn_top    = -Z + planck_top(j)
        Zdn_bottom = -Z + planck_bottom(j)
        source_up(j) = Zup_top    - Tdouble(j) * Zup_bottom
        source_dn(j) = Zdn_bottom - Tdouble(j) * Zdn_top
      else
        source_up(j) = 0.0_jprb
        source_dn(j) = 0.0_jprb
      end if
    end do

    ! Method in the older IFS radiation scheme
    !    do j = 1, n
    !      Z = od(j) / (3.59712_jprd + od(j))
    !      planck_mean = 0.5_jprd * (planck_top(j) + planck_bottom(j))
    !      
    !      source_up(j) = (1.0_jprd-T(j)) * (planck_mean + (planck_top(j)    - planck_mean) * Z)
    !      source_dn(j) = (1.0_jprd-T(j)) * (planck_mean + (planck_bottom(j) - planck_mean) * Z)
    !    end do

#ifdef DO_DR_HOOK_TWO_STREAM
    if (lhook) call dr_hook('radiation_two_stream:calc_no_scattering_transmittance_lw',1,hook_handle)
#endif

  end subroutine calc_no_scattering_transmittance_lw
   
   
  !---------------------------------------------------------------------
  ! Compute the shortwave reflectance and transmittance to diffuse
  ! radiation using the Meador & Weaver formulas, as well as the
  ! "direct" reflection and transmission, which really means the rate
  ! of transfer of direct solar radiation (into a plane perpendicular
  ! to the direct beam) into diffuse upward and downward streams at
  ! the top and bottom of the layer, respectively.  Finally, E0 is the
  ! transmittance of the atmosphere to direct radiation with no
  ! scattering.
  subroutine calc_reflectance_transmittance_sw(n, mu0, od, ssa, &
       &      gamma1, gamma2, gamma3, Rdiff, Tdiff, Rdir, Tdir, E0)
    
#ifdef DO_DR_HOOK_TWO_STREAM
    use yomhook, only : lhook, dr_hook
#endif

    integer, intent(in) :: n

    ! Cosine of solar zenith angle
    real(jprb), intent(in) :: mu0

    ! Optical depth and single scattering albedo
    real(jprb), intent(in), dimension(n) :: od, ssa

    ! The three transfer coefficients from the two-stream
    ! differentiatial equations (computed by calc_two_stream_gammas)
    real(jprb), intent(in), dimension(n) :: gamma1, gamma2, gamma3

    ! The direct reflectance and transmittance, i.e. the fraction of
    ! incoming direct solar radiation incident at the top of a layer
    ! that is either reflected back (Rdir) or scattered but
    ! transmitted through the layer to the base (Tdir)
    real(jprb), intent(out), dimension(n) :: Rdir, Tdir

    ! The diffuse reflectance and transmittance, i.e. the fraction of
    ! diffuse radiation incident on a layer from either top or bottom
    ! that is reflected back or transmitted through
    real(jprb), intent(out), dimension(n) :: Rdiff, Tdiff

    ! Transmittance of the direct been with no scattering
    real(jprb), intent(out), dimension(n) :: E0

    real(jprd) :: gamma4, alpha1, alpha2, k, RT_factor
    real(jprd) :: exponential0 ! = exp(-od/mu0)
    real(jprd) :: exponential  ! = exp(-k*od)
    real(jprd) :: exponential2 ! = exp(-2*k*od)
    real(jprd) :: k_mu0, k_gamma3, k_gamma4
    real(jprd) :: k_2_exponential, od_over_mu0
    integer    :: j

#ifdef DO_DR_HOOK_TWO_STREAM
    real(jprb) :: hook_handle

    if (lhook) call dr_hook('radiation_two_stream:calc_reflectance_transmittance_sw',0,hook_handle)
#endif

    do j = 1, n
      od_over_mu0 = max(od(j) / mu0, 0.0_jprd)
      ! In the IFS this appears to be faster without testing the value
      ! of od_over_mu0:
      if (.true.) then
!      if (od_over_mu0 > 1.0e-6_jprd) then
        gamma4 = 1.0_jprd - gamma3(j)
        alpha1 = gamma1(j)*gamma4    + gamma2(j)*gamma3(j) ! Eq. 16
        alpha2 = gamma1(j)*gamma3(j) + gamma2(j)*gamma4    ! Eq. 17
        
        ! Note that if the minimum value is reduced (e.g. to 1.0e-24)
        ! then noise starts to appear as a function of solar zenith
        ! angle
        k = sqrt(max((gamma1(j) - gamma2(j)) * (gamma1(j) + gamma2(j)), &
             &       1.0e-12_jprd)) ! Eq 18
        k_mu0 = k*mu0
        k_gamma3 = k*gamma3(j)
        k_gamma4 = k*gamma4
        ! Check for mu0 <= 0!
        exponential0 = exp_fast(-od_over_mu0)
        E0(j) = exponential0
        exponential = exp_fast(-k*od(j))
        
        exponential2 = exponential*exponential
        k_2_exponential = 2.0_jprd * k * exponential
        
        if (k_mu0 == 1.0_jprd) then
          k_mu0 = 1.0_jprd - 10.0_jprd*epsilon(1.0_jprd)
        end if
        
        RT_factor = 1.0_jprd / (k + gamma1(j) + (k - gamma1(j))*exponential2)
        
        ! Meador & Weaver (1980) Eq. 25
        Rdiff(j) = gamma2(j) * (1.0_jprd - exponential2) * RT_factor
        
        ! Meador & Weaver (1980) Eq. 26
        Tdiff(j) = k_2_exponential * RT_factor
        
        ! Here we need mu0 even though it wasn't in Meador and Weaver
        ! because we are assuming the incoming direct flux is defined
        ! to be the flux into a plane perpendicular to the direction of
        ! the sun, not into a horizontal plane
        RT_factor = mu0 * ssa(j) * RT_factor / (1.0_jprd - k_mu0*k_mu0)
        
        ! Meador & Weaver (1980) Eq. 14, multiplying top & bottom by
        ! exp(-k*od) in case of very high optical depths
        Rdir(j) = RT_factor &
             &  * ( (1.0_jprd - k_mu0) * (alpha2 + k_gamma3) &
             &     -(1.0_jprd + k_mu0) * (alpha2 - k_gamma3)*exponential2 &
             &     -k_2_exponential*(gamma3(j) - alpha2*mu0)*exponential0)
        
        ! Meador & Weaver (1980) Eq. 15, multiplying top & bottom by
        ! exp(-k*od), minus the 1*exp(-od/mu0) term representing direct
        ! unscattered transmittance.  
        Tdir(j) = RT_factor * ( k_2_exponential*(gamma4 + alpha1*mu0) &
            & - exponential0 &
            & * ( (1.0_jprd + k_mu0) * (alpha1 + k_gamma4) &
            &    -(1.0_jprd - k_mu0) * (alpha1 - k_gamma4) * exponential2) )

      else
        ! Low optical-depth limit; see equations 19, 20 and 27 from
        ! Meador & Weaver (1980)
        Tdiff(j) = 1.0_jprb - gamma1(j) * od(j)
        Rdiff(j) = gamma2(j) * od(j)
        Tdir(j)  = (1.0_jprb - gamma3(j)) * ssa(j) * od(j)
        Rdir(j)  = gamma3(j) * ssa(j) * od(j)
        E0(j)    = 1.0_jprd - od_over_mu0
      end if
    end do
    
#ifdef DO_DR_HOOK_TWO_STREAM
    if (lhook) call dr_hook('radiation_two_stream:calc_reflectance_transmittance_sw',1,hook_handle)
#endif
 
  end subroutine calc_reflectance_transmittance_sw
  
end module radiation_two_stream
