! radiation_single_level.f90 - Derived type for single-level fields
!
! Copyright (C) 2014-2015 ECMWF
!
! Author:  Robin Hogan
! Email:   r.j.hogan@ecmwf.int
! License: see the COPYING file for details
!

module radiation_single_level

  use parkind1, only : jprb

  implicit none

  !---------------------------------------------------------------------
  ! Derived type to contain variables that don't vary with height;
  ! mostly they are surface properties
  type single_level_type
     real(jprb), allocatable, dimension(:) :: &
          &   cos_sza, &       ! (ncol) Cosine of solar zenith angle
          &   skin_temperature ! (ncol) Skin temperature (K)

     ! Shortwave albedo: if sw_albedo_direct is not allocated then
     ! sw_albedo will be used for both direct and diffuse solar
     ! radiation; otherwise, sw_albedo will be used for diffuse
     ! radiation and sw_albedo_direct for direct radiation.
     real(jprb), allocatable, dimension(:,:) :: &
          &   sw_albedo, &        ! (ncol,nalbedobands)
          &   sw_albedo_direct    ! (ncol,nalbedobands) 

     real(jprb), allocatable, dimension(:,:) :: &
          &   lw_emissivity       ! (ncol,nemissbands) Longwave emissivity

     ! Incoming solar irradiance at the Earth is specified as the
     ! total across the shortwave spectrum. Note that this needs to be
     ! adjusted for Earth-Sun distance, solar cycle etc. To get
     ! normalized fluxes out, simply set this to 1.0.
     real(jprb) :: solar_irradiance = 1366.0_jprb ! W m-2 

     ! If config%use_spectral_solar_irradiance==true then this will be
     ! scaled by spectral_solar_scaling
     real(jprb), allocatable, dimension(:) :: &
          &   spectral_solar_scaling ! (n_bands_sw)
 
     ! Seed for random number generator in McICA; it is expected that
     ! the host model generates this from the model time, longitude
     ! and latitude, in order that the model is deterministic
     integer, allocatable, dimension(:) :: iseed ! (ncol)

   contains
     procedure :: allocate   => allocate_single_level
     procedure :: deallocate => deallocate_single_level
     procedure :: init_seed_simple

  end type single_level_type

contains
  
  !---------------------------------------------------------------------
  subroutine allocate_single_level(this, ncol, nalbedobands, nemisbands, &
       &                           use_sw_albedo_direct)

    use yomhook, only : lhook, dr_hook

    class(single_level_type), intent(inout) :: this
    integer,                  intent(in)    :: ncol, nalbedobands, nemisbands
    logical,        optional, intent(in)    :: use_sw_albedo_direct

    real(jprb) :: hook_handle

    if (lhook) call dr_hook('radiation_single_level:allocate',0,hook_handle)

    call this%deallocate()

    allocate(this%cos_sza(ncol))
    allocate(this%skin_temperature(ncol))
    allocate(this%sw_albedo(ncol, nalbedobands))

    if (present(use_sw_albedo_direct)) then
      if (use_sw_albedo_direct) then
        allocate(this%sw_albedo_direct(ncol, nalbedobands))
      end if
    end if

    allocate(this%lw_emissivity(ncol, nemisbands))
    allocate(this%iseed(ncol))

    if (lhook) call dr_hook('radiation_single_level:allocate',1,hook_handle)

  end subroutine allocate_single_level


  !---------------------------------------------------------------------
  subroutine deallocate_single_level(this)

    use yomhook, only : lhook, dr_hook

    class(single_level_type), intent(inout) :: this

    real(jprb) :: hook_handle

    if (lhook) call dr_hook('radiation_single_level:deallocate',0,hook_handle)

    if (allocated(this%cos_sza)) then
      deallocate(this%cos_sza)
    end if
    if (allocated(this%skin_temperature)) then
      deallocate(this%skin_temperature)
    end if
    if (allocated(this%sw_albedo)) then
      deallocate(this%sw_albedo)
    end if
    if (allocated(this%sw_albedo_direct)) then
      deallocate(this%sw_albedo_direct)
    end if
    if (allocated(this%lw_emissivity)) then
      deallocate(this%lw_emissivity)
    end if
    if (allocated(this%iseed)) then
      deallocate(this%iseed)
    end if

    if (lhook) call dr_hook('radiation_single_level:deallocate',1,hook_handle)

  end subroutine deallocate_single_level


  !---------------------------------------------------------------------
  ! Unimaginative initialization of random-number seeds
  subroutine init_seed_simple(this, istartcol, iendcol)
    class(single_level_type), intent(inout) :: this
    integer, intent(in)                     :: istartcol, iendcol

    integer :: jcol

    if (.not. allocated(this%iseed)) then
      allocate(this%iseed(istartcol:iendcol))
    end if

    do jcol = istartcol,iendcol
      this%iseed(jcol) = jcol
    end do
  end subroutine init_seed_simple

end module radiation_single_level
