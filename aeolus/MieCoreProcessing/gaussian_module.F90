module gaussian_module
  !  #[ Description
  !---------------------------------------------------
  ! purpose: a module to define a Gaussian function
  ! 
  !    Written by:  Jos de Kloe.
  !    created:     11-Sep-2008 (copy from function already defined
  !                              in random_gaussian.F90)
  !
  !    Modifications
  !    -------------
  !  13-Oct-2008 J. de Kloe  added optional fwhm parameter
  !
  !---------------------------------------------------
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AeolusConstants, only: pi
  USE numerics, only: r8_
  !  #]
  !  #[ parameters
  implicit none
  real(r8_), parameter :: two_pi      = pi*2._r8_
  !  #]
contains
  !-------------------
  function gaussian(x,dx,sigma,fwhm) result(y)
    !  #[
    real(r8_), intent(in) :: x,dx ! input
    real(r8_), optional, intent(in) :: sigma ! optional input
    real(r8_), optional, intent(in) :: fwhm  ! optional input
    real(r8_)                       :: y     ! result
    
    ! local variable
    real(r8_) :: fac, tmp_sigma

    ! local parameters
    ! note that filling them at compile time is not possible, because
    ! sqrt() and log() may not be used for filling real parameters
    ! according to the ansi Fortran90 standard
    real(r8_), save :: sqrt_two_pi          = 0.0_r8_
    real(r8_), save :: fwhm_to_sigma_factor = 0.0_r8_
    logical,   save :: first_call = .true.
                           
    if (first_call) then
       fwhm_to_sigma_factor = 1._r8_/(2._r8_*sqrt(2._r8_*log(2._r8_)))
       sqrt_two_pi = sqrt(two_pi)
       first_call = .false.
    end if

    ! Check that either sigma or fwhm is present in the call
    if (.not. present(sigma) .and. .not. present(fwhm)) then
       print *,"ERROR in function: gaussian"
       print *,"either sigma or fwhm should be present to describe its width"
       print *,"both seem currently missing ..."
       stop 1
    end if
    if (present(sigma) .and. present(fwhm)) then
       print *,"ERROR in function: gaussian"
       print *,"either sigma or fwhm should be present to describe its width"
       print *,"both seem currently present ..."
       stop 1
    end if

    if (present(fwhm)) then
       ! NOTE: for a Gaussian shape, sigma is NOT equal to FHWM !!!!!!!!!
       ! a conversion factor of 1/(2 sqrt(2 ln(2))) = 1/2.3548 is needed ....
       ! See for this factor: 
       !    http://mathworld.wolfram.com/GaussianFunction.html
       ! or the E2S DPM, p.B-1
       tmp_sigma = fwhm*fwhm_to_sigma_factor
    else
       tmp_sigma = sigma
    end if

    fac = -0.5_r8_*(x-dx)*(x-dx)/(tmp_sigma*tmp_sigma)
    y = exp(fac)/(tmp_sigma*sqrt_two_pi)

  end function gaussian
    !  #]
    !-------------------
end module gaussian_module
