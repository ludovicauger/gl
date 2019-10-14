module MolScat
  !  #[ Description
  !---------------------------------------------------
  ! purpose: a module to calculate molecular extinction and
  !          backscatter, as a function of atmospheric
  !          temperature and pressure.
  !          (based on the report by Wiel Wauben:
  !           KNMI, Scientific Report; WR 96-01, by W.M.F. Wauben
  !           "a new algorithm for total ozone retrieval from direct
  !            sun measurements with a filter instrument"
  !          (see my collection, article nr. 56)
  !
  ! Written by:  Jos de Kloe, KNMI
  ! created:     03-03-2005
  !
  ! Modifications:
  !  12-Dec-2008  J. de Kloe   make all real constants 8 byte precision
  !  13-Nov-2013  M. Rennie    Alternative molecular scattering formula
  !  19-Nov-2013  M. Rennie    Add cloud extinction calc and another
  !                            alternative molecular scattering calc
  !  14-Apr-2017  J. de Kloe   phase out verbosity code and add a safety
  !                            check to prevent double initialisation
  !---------------------------------------------------
  !  #]
  !  #[ Modules used
  USE AeolusConstants, only: pi
  USE AeolusConstants, only: adm_laser_wavelength => lambda
  USE AeolusConstants, only: kb ! the Boltzmann constant in [J/K]

  !  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  USE numerics, only: r8_,missing_real, missing_indicator_real
  USE Logging,  only: logmsg,log_info

  !  #]
  !  #[ module parameters and variables
  implicit none

  ! module parameters

  ! the Boltzmann constant in [J/K]
  real(r8_), parameter :: k = kb*1.e4_r8_ ! convert from si to cgs units
  ! remember: p = n.k.T 
  !   in s.i.:   in cgs:
  ! p [Pa]       [hPa]
  ! n [m^-3]     [cm^-3]
  ! T [K]        [K]
  ! so in s.i.:
  ! k = p/nT = [Pa.m^3/K] = [N.m/K] = [J/K]
  ! and in c.g.s.:
  ! k = p/nT = [hPa.cm^3/K] = [10^-4.N.m/K] = 10^-4.[J/K]

  real(r8_), parameter :: n_s = 2.54743e19_r8_  ! numberdensity at standard P and T
  real(r8_), parameter :: ns2 = n_s*n_s         ! n_s^2
  real(r8_), parameter :: rho_n = 0.03178_r8_   ! near 306 nm
  real(r8_), parameter :: dz = 100._r8_         ! cm per meter
  real(r8_), parameter :: pi3 = pi*pi*pi    ! pi^3
  real(r8_), parameter :: factor3 = ( (6._r8_+3._r8_*rho_n)/&
                                      (6._r8_-7._r8_*rho_n) ) ! eq 4.5
                                ! = 1.05500611126177
  ! module variables
 !  integer, public, save :: Verbosity = VerbosityError 
  logical,   save :: is_initialised = .false.
  real(r8_), save :: lambda_mu,  lambda_cm, lambda_nm
  real(r8_), save :: lmt, m_s, l4, sigma_z_mol
  real(r8_), save :: factor1, factor2
  !  #]
contains
  !-----------------------------------
  subroutine InitMolScatModule() !ChoosenVerbosity)
    !  #[
 !    integer, optional, intent(in) :: ChoosenVerbosity

    if (is_initialised) return ! nothing to do
    
    call logmsg(log_info,"Initialising MolScat Module")

    is_initialised = .true.

    ! set verbosity if needed
 !    IF (present(ChoosenVerbosity)) Verbosity = ChoosenVerbosity

    lambda_mu = adm_laser_wavelength*1e6_r8_ ! laser wavelength in micro-meter
    lambda_cm = adm_laser_wavelength*1e2_r8_ ! laser wavelength in [cm]
    lambda_nm = adm_laser_wavelength*1e9_r8_ ! laser wavelength in nanometres

    ! refractive index of air:       ! see eq. 4.7
    lmt = 1._r8_/(lambda_mu*lambda_mu)
    m_s = 1._r8_ + &
          1.e-8_r8_ * (5791817._r8_/(238.0185_r8_ - lmt) + &
          167909._r8_/( 57.362_r8_  - lmt))

    ! refractive index of air at 589 nm is 1.00029 according to BINAS, 
    ! table 18c. This gives for the above calculation:
    !         1.00028569773896 for 355 nm
    ! or      1.00027713833779 for 589 nm     so this seems close enough

    l4  = lambda_cm**4                       
    factor1 = (24._r8_*pi3/(l4*ns2))               ! eq 4.5
    factor2 = ((m_s*m_s-1._r8_)**2/(m_s*m_s+2)**2) ! eq 4.5
    sigma_z_mol = factor1*factor2*factor3          ! eq 4.5

 !   IF (Verbosity .ge. VerbosityReport) THEN
 !                                           ! values for 355 nm
 !      print *,"m_s         = ",m_s         ! 1.00028569773896
 !      print *,"l4          = ",l4          ! 1.58823001594309E-18
 !      print *,"factor1     = ",factor1     ! 7.22009605405709E-19
 !      print *,"factor2     = ",factor2     ! 3.62735209265506E-8
 !      print *,"factor3     = ",factor3     ! 1.05500611126177
 !      print *,"sigma_z_mol = ",sigma_z_mol ! 2.76304312629617E-26
 !   END IF

  end subroutine InitMolScatModule
    !  #]
  !-----------------------------------
  ! real calculation using p and T
  ! copied from: ../adm/src/MolScat
  function calc_molecular_extinction(p,t) result(sigma_m)
    !  #[
    real(r8_) :: p, t    ! input
    real(r8_) :: sigma_m ! result
    ! local variable
    real(r8_) :: n_z

    IF (.not. is_initialised) THEN
       print *,"ERROR in calc_molecular_extinction:"
       print *,"the MolScat module should be initialised before use !!"
       stop 1
    END IF

    IF (missing_real(p) .or. missing_real(t)) THEN
       sigma_m = missing_indicator_real
       return
    END IF
    
    n_z = p/(k*t)
    !print *, 'n_z',n_z
    sigma_m = sigma_z_mol * n_z * dz ! eq. 4.1

  end function calc_molecular_extinction
    !  #]
  function calc_molecular_backscatter(p,t) result(beta_m)
    !  #[
    real(r8_) :: p, t   ! input
    real(r8_) :: beta_m ! result
    ! local variable
    real(r8_) :: sigma_m

    !      sigma_m = 8*pi*beta_m/3
    ! so   beta_m  = 3*sigma_m/(8*pi)
    ! see [RD1] (wales), p.A3, or [RD3] (dera), p. 50.
    ! Note that in these references the symbol alpha is
    ! used for extinction

    IF (.not. is_initialised) THEN
       print *,"ERROR in calc_molecular_backscatter:"
       print *,"the MolScat module should be initialised before use !!"
       stop 1
    END IF

    IF (missing_real(p) .or. missing_real(t)) THEN
       beta_m = missing_indicator_real
       return
    END IF

    sigma_m = calc_molecular_extinction(p,t)
    beta_m  = 3._r8_*sigma_m/(8._r8_*pi)

  end function calc_molecular_backscatter
    !  #]
  function calc_molecular_backscatter2(p,t) result(beta_m)
    !  #[
    ! alternative calculation based on 
    ! from eq.2.134 of Laser Remote Sensing (R. Measures,1984)
    ! by M. Rennie

    real(r8_) :: p, t   ! input in hPa, and K
    real(r8_) :: beta_m ! result [m-1 sr-1]
    ! local variable
    real(r8_) :: N, cross_r

    IF (missing_real(p) .or. missing_real(t)) THEN
       beta_m = missing_indicator_real
       return
    END IF
    
    !ideal gas equation; convert pressure from hPa to Pa
    N=100._r8_*p/(kb*T)   ! molecules/volume  [1/m^3]
    
    !Rayleigh backscattering cross-section, 
    !from eq.2.134 of Laser Remote Sensing (R. Measures,1984) 
    cross_r=5.45E-32_r8_*(550_r8_/lambda_nm)**4.0_r8_   ![m^2/sr]

    !atmospheric volume backscattering coefficient
    beta_m=N*cross_r   ! [m^-1sr^-1]

  end function calc_molecular_backscatter2
    !  #]

  function calc_molecular_backscatter3(p,t) result(beta_m)
    !  #[
    ! alternative calculation: 
    ! The exponent should be 4.09 instead of 4.0  to account for 
    ! dispersion of the index of refraction of air.  From book 
    ! called Scattering 2001 E. R. Pike et al.
    ! by M. Rennie

    real(r8_) :: p, t   ! input in hPa, and K
    real(r8_) :: beta_m ! result [m-1 sr-1]

    IF (missing_real(p) .or. missing_real(t)) THEN
       beta_m = missing_indicator_real
       return
    END IF

    !atmospheric volume backscattering coefficient
    ! units: p in [hPa]; T in [K], output:  [m^-1sr^-1]
     beta_m = 1.38_r8_ * ((550._r8_/lambda_nm)**4.09_r8_) * &
                     ((p/1013._r8_)*(288._r8_/t))*1.e-6_r8_

  end function calc_molecular_backscatter3
    !  #]
  function calc_cloud_extinction(p,t,clwc,ciwc) result(sigma_c)
    !  #[
    ! calculate the extinction coefficient for cloud, both liquid droplets
    ! and ice particles.  Based on Mie theory as explained in 
    ! A. Kokhanovskyi, Optical Properties of Terrestrial Clouds, 2004
    ! by M. Rennie

    real(r8_) :: p, t, clwc, ciwc   ! input in hPa, K, cloud liquid/ice 
                                    ! contents from IFS are unitless 
                                    !(specific cloud water/ice content)
    real(r8_) :: sigma_c ! result [m-1 sr-1]
    ! local variable
    real(r8_) :: R
    real(r8_) :: air_density, liq_water_density,ice_water_density
    real(r8_) :: liquid_eff_radius, ice_eff_radius, ice_eff_size 
    real(r8_) :: extinction_water, extinction_ice, total_cloud_extinction  
    
    IF (missing_real(p) .or. missing_real(t) .or. &
        missing_real(clwc) .or. missing_real(ciwc)) THEN
       sigma_c = missing_indicator_real
       return
    END IF

    !initialise
    extinction_ice=0._r8_
    extinction_water=0._r8_

    !specific gas constant for dry air is 287.058 J/(kg·K) in SI units
    R=287.058_r8_
    !air density in SI units (kg/m^3)
    air_density=p*100._r8_/(R*T)

    !liquid water density at 0 degrees Celsius
    liq_water_density=999.8395_r8_   !kg/m^3

    !ice water density at 0 degrees Celsius
    ice_water_density=916.7_r8_    !kg/m^3

    !liquid water effective radius in metres.  Need pressure in hPa
    ! formula from Gert-Jan's paper 2002
    liquid_eff_radius=(-3.8E-2_r8_*p + 43.8_r8_)*1.0E-6_r8_   ! m

    !calculate extinction coeffficients (m^-1) from water cloud.  This is 
    !valid only in the visible range of the EM spectrum and for 
    ! comparitively large droplets (see the ref.)
    extinction_water=(3._r8_/2._r8_)*((clwc*air_density)/ &
                     (liquid_eff_radius*liq_water_density))


    !ice water effective radius in micrometers; input temperature in celsius  Ou and Liou (1995)
    ice_eff_size=326.3_r8_ +(T-273.15_r8_)*(12.42_r8_ + (T-273.15_r8_)* &
                             (0.197_r8_ + (T-273.15_r8_)*0.0012_r8_))
    ice_eff_radius=-2.2054_r8_ + 0.56383_r8_*ice_eff_size + 5.6416E-3_r8_*ice_eff_size**2.0_r8_ &
                   -3.0954E-5_r8_*ice_eff_size**3.0_r8_ +1.2601E-7_r8_*ice_eff_size**4.0_r8_

    !recommended minimum from A. Kokhanovsky 2004
    IF (ice_eff_radius .lt. 25._r8_) THEN
      ice_eff_radius=25._r8_ 
    END IF

    !calculate extinction coeffficients (m^-1) from ice cloud
    extinction_ice=(3._r8_/2._r8_)*((ciwc*air_density)/(ice_eff_radius*1.0E-6_r8_*ice_water_density))

    !total cloud extinction from liquid and ice
    total_cloud_extinction = extinction_ice + extinction_water

    sigma_c = total_cloud_extinction

  end function calc_cloud_extinction
    !  #]

  !-----------------------------------
  ! climatological only based on z
  ! copied from: ../adm/src/AtmState
  function get_ref_mol_scat(wanted_z,two_digits_only) result(mol_scat)
    !  #[
    ! inputs
    real(r8_)         :: wanted_z        ! height in [m] 
    logical, optional :: two_digits_only ! optional switch

    ! output
    real(r8_) :: mol_scat
    
    ! local variable
    character(15)      :: txt_beta_m
    integer            :: ios

    if (missing_real(wanted_z)) then
       mol_scat = missing_indicator_real
       return
    end if

    mol_scat = AtmScatMol(adm_laser_wavelength,wanted_z)

    ! this rather dirty workaround trick is needed to remain compatible
    ! with the lite ascii datafiles, in which this number was written with
    ! a precision of only 2 digits after the period.
    if (present(two_digits_only)) then
       if (two_digits_only) then
          write (txt_beta_m,"(es10.2E2)",iostat=ios) mol_scat
          IF (ios .ne. 0) goto 999
          read(txt_beta_m,*,iostat=ios) mol_scat
          IF (ios .ne. 0) goto 999
       end if
    end if
    return

999 mol_scat = missing_indicator_real

  end function get_ref_mol_scat
    !  #]
  function AtmScatMol(rLamb,z) result(mol_scat)
    !  #[

    ! SUBROUTINE AtmScatMol
    !
    ! G.J. Marseille
    ! KNMI
    ! August 2002
    !
    !   PURPOSE
    !   -------
    !   Molecular backscatter as a function of height and laser wavelength.
    !         
    !   INTERFACE
    !   ---------
    !   call AtmScatMol
    !
    !   AtmScatMol is called by AtmScatRef
    !
    !   METHOD
    !   ------
    !   Parameterization of DERA (Vaughan et al.)
    !   see as source for this formula and its parameters
    !   the DIAL report [RD2], p. 82, zie map 2, artikel 52
    !
    !   INPUT
    !   -----
    !   rLamb   - laser wavelength
    !
    !   OUTPUT
    !   -----
    !   Reference molecular backscatter profile
    !         
    ! =============================================================

    ! input
    real(r8_) :: rLamb
    real(r8_) :: z

    ! output
    real(r8_) :: mol_scat

    ! local parameters and variables
    real(r8_), parameter :: rLamb0 = 1.06E-6_r8_ ! ref. wavelength (1 micron)
    real(r8_), parameter :: rZmol  = 8000._r8_   ! ??? length in [m]

    ! used: nLevsRaw, rzp(*,1) = heigth
    !       nbRgate= 3
    !       rlamb = laser wavelength (input)
    
    mol_scat = 1.0E-7_r8_ * (rLamb0/rLamb)**4  * EXP( -z/rZmol )

    RETURN
  END function AtmScatMol
  !  #]
  !-----------------------------------
end module MolScat
