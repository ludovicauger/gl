module lorentzian_module
  !  #[ Description
  !---------------------------------------------------
  ! purpose: a module to define a lorentzian function
  !          also known as Cauchy distribution
  !          or Cauchy-Lorentz distribution,
  !
  !    Written by:  Jos de Kloe, KNMI.
  !    created:     11-Sep-2008 (inspired by the SpecTrans function
  !                 defined in the LIPAS package, by G.J.Marseille,KNMI)
  !    note that this lorentzian is scaled to have a maximum of 1 at
  !    x=x_mid. Most published versions scale the function to have
  !    an integral of 1 when integrated from -Inf to +Inf
  !    see for example:
  !        http://mathworld.wolfram.com/LorentzianFunction.html
  !    and:
  !        http://en.wikipedia.org/wiki/Cauchy_distribution
  !
  !    Modifications
  !    -------------
  !    22-Sep-2008 J. de Kloe   Initial version
  !    30-Sep-2008 J. de Kloe   removed some faulty CR/LF characters
  !    21-Oct-2008 J. de Kloe   added the airy function used by the E2S
  !  !---------------------------------------------------
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AeolusConstants, only: pi
  USE numerics, only: r8_
  !  #]
  !  #[ variables
  implicit none
  !  #]
contains
  !-------------------
  function lorentzian(x,x_mid,fwhm) result(y)
    !  #[
    real(r8_), intent(in) :: x,x_mid,fwhm ! input
    real(r8_)             :: y            ! result
    
    ! local variable
    real(r8_) :: denominator

    denominator = 1._r8_ + ((x-x_mid)/(0.5*fwhm))**2
    y = 1._r8_/denominator

  end function lorentzian
    !  #]
  function airy(Center_Fiz_Wavelength,Fiz_FSR_Wavelength,&
                Fiz_FWHM_Wavelength,wavelength) result(airy_result)
    !  #[
    real(r8_), intent(in) :: Center_Fiz_Wavelength ! input
    real(r8_), intent(in) :: Fiz_FSR_Wavelength    ! input
    real(r8_), intent(in) :: Fiz_FWHM_Wavelength   ! input
    real(r8_), intent(in) :: wavelength            ! input
    real(r8_)             :: airy_result           ! result

    ! local variable
    real(r8_) :: E2S_A_factor, E2S_B_factor
    integer   :: n

    ! See the E2S DPM, appendix A,
    ! for the definition of this function.

    ! Note that the airy function approaches the shape of the lorentzian
    ! when Fiz_FSR_Wavelength becomes very large.
    ! However, for realistic numbers a clear deviation can be seen
    ! when the curve comes below the half-maximum level.

    ! todo: 
    ! the calculation of these 2 factors A and B can easily be moved
    ! to an init routine: init_airy_function
    ! Since the airy function itself is called many times from within a loop
    ! this would be somewhat more efficient.
    ! However, my calculations do not yet seem to have a bottle-neck
    ! here, so postpone this untill its really needed.

    ! todo: create a frequency version of airy as well???

    E2S_A_factor = pi/(1._r8_/Center_Fiz_Wavelength - &
                       1._r8_/(Center_Fiz_Wavelength+Fiz_FSR_Wavelength) )
    n = floor(E2S_A_factor/(Center_Fiz_Wavelength*pi))
    E2S_A_factor = pi*n*Center_Fiz_Wavelength
    E2S_B_factor = 1._r8_/(sin(E2S_A_factor/&
                               (Center_Fiz_Wavelength+&
                                0.5_r8_*Fiz_FWHM_Wavelength)))**2

    ! calculate the airy function the E2S way
    airy_result = &
         1._r8_/(1._r8_+E2S_B_factor*(sin(E2S_A_factor/wavelength)**2))

  end function airy
    !  #]
    !-------------------
end module lorentzian_module
