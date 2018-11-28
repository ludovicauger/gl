!> Interfaces to be called from C++ for Fortran handling of model fields
module interpolator_interface

  use parkind1             , only : jprb, jpim
  use yomcst               , only : rpi
  use geometry_mod         , only : geometry

  use iso_c_binding
  use config_mod
  ! TODO:
  ! use interpolator_mod
  ! use interpolator_ad_mod
  use fields_mod

  implicit none

  type attr_interp
    ! TODO type(t_interpol)       :: attr
  end type attr_interp

! ------------------------------------------------------------------------------
contains

  ! ------------------------------------------------------------------------------
  subroutine interpolator_new_c(c_self, c_conf, c_xx) &
    & bind(c,name='interpolator_new_f90')

    implicit none
    type(c_ptr)   , intent(inout) :: c_self
    type(c_ptr)   , intent(in)    :: c_conf
    type(c_ptr)   , intent(inout) :: c_xx

    type(attr_interp)    , pointer   :: self
    type(fields),          pointer   :: xx

    call c_f_pointer(c_xx,xx)
    allocate(self)

!    self%attr%g0 => xx%geom
!    self%attr%g1 => xx%geom
!    self%attr%is_3d=.true.
!    self%attr%is_optimized=.false.
!    if ( config_element_exists(c_conf, "grid_2d")) then
!      self%attr%is_3d = .false.
!    endif
!    call interpolator_new(self%attr)
!    if ( config_element_exists(c_conf, "id_interpol")) then
!      self%attr%id_interpol = config_get_int(c_conf,"id_interpol")
!    endif
!    if ( config_element_exists(c_conf, "filter")) then
!      self%attr%filter = config_get_int(c_conf,"filter")
!    endif
!    if ( config_element_exists(c_conf, "trigo")) then
!      self%attr%is_interpolator_trigo = .true.
!    endif
!    if ( config_element_exists(c_conf, "optimized")) then
!      self%attr%is_optimized = .true.
!      self%attr%opt_mini = config_get_real(c_conf,"optimized")
!    endif
!    call interpolator_setup(self%attr)
!
!    c_self = c_loc(self)
!    if ( config_element_exists(c_conf, "from_resolution").or. &
!      & config_element_exists(c_conf, "to_resolution") ) then
!      call interpolator_set_c(c_self,c_conf)
!    endif

  end subroutine interpolator_new_c
  ! ------------------------------------------------------------------------------
  subroutine interpolator_ad_new_c(c_self, c_conf, c_xx) &
    & bind(c,name='interpolator_ad_new_f90')

    implicit none
    type(c_ptr)   , intent(inout) :: c_self
    type(c_ptr)   , intent(in)    :: c_conf
    type(c_ptr)   , intent(inout) :: c_xx

    type(attr_interp)    , pointer   :: self
    type(fields),          pointer   :: xx

    call c_f_pointer(c_xx,xx)
    allocate(self)

!    self%attr%g0 => xx%geom
!    self%attr%g1 => xx%geom
!
!    self%attr%is_3d=.true.
!    if ( config_element_exists(c_conf, "grid_2d")) then
!      self%attr%is_3d = .false.
!    endif
!    call interpolator_new(self%attr)
!    if ( config_element_exists(c_conf, "id_interpol")) then
!      self%attr%id_interpol = config_get_int(c_conf,"id_interpol")
!    endif
!    if ( config_element_exists(c_conf, "filter")) then
!      self%attr%filter = config_get_int(c_conf,"filter")
!    endif
!    if ( config_element_exists(c_conf, "trigo")) then
!      self%attr%is_interpolator_trigo = .true.
!    endif
!    call interpolator_setup_ad(self%attr)

    c_self = c_loc(self)
!    if ( config_element_exists(c_conf, "from_resolution").or. &
!      & config_element_exists(c_conf, "to_resolution") ) then
!      call interpolator_set_c(c_self,c_conf)
!    endif

  end subroutine interpolator_ad_new_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_delete_c(c_self) &
    & bind(c,name='interpolator_delete_f90')

    implicit none
    type(c_ptr), intent(inout) :: c_self
    type(attr_interp), pointer :: self

    call c_f_pointer(c_self,self)
!    call interpolator_delete(self%attr)
    deallocate(self)
    c_self = c_null_ptr

    return
  end subroutine interpolator_delete_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_new_copy_c(c_self, c_other) &
    & bind(c,name='interpolator_new_copy_f90')

    implicit none
    type(c_ptr)   , intent(inout) :: c_self
    type(c_ptr)   , intent(inout) :: c_other

    type(attr_interp)    , pointer   :: self
    type(attr_interp)    , pointer   :: other

    allocate(self)
    call c_f_pointer(c_other,other)
!    call interpolator_copy(self%attr, other%attr)
    c_self = c_loc(self)

  end subroutine interpolator_new_copy_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_copy_c(c_self, c_other) &
    & bind(c,name='interpolator_copy_f90')

    implicit none
    type(c_ptr)   , intent(inout) :: c_self
    type(c_ptr)   , intent(inout) :: c_other

    type(attr_interp)    , pointer   :: self
    type(attr_interp)    , pointer   :: other

    call c_f_pointer(c_self,self)
    call c_f_pointer(c_other,other)
!    call interpolator_copy(self%attr, other%attr)
!    if ( self%attr%is_adjoint .neqv. other%attr%is_adjoint) then
!      call interpolator_delete_mptab(self%attr)
!      if ( self%attr%is_adjoint) then
!        call interpolator_make_mptab_ad(self%attr)
!      else
!        call interpolator_make_mptab(self%attr)
!      endif
!    endif

  end subroutine interpolator_copy_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_set_c(c_self, c_conf) &
    & bind(c,name='interpolator_set_f90')

    implicit none
    type(c_ptr)    , intent(in)    :: c_self
    type(c_ptr)    , intent(in)    :: c_conf

    type(attr_interp)     , pointer       :: self
    integer(kind=jpim)                    :: trunc, target_trunc

    call c_f_pointer(c_self,self)

!    trunc = -1
!    if ( config_element_exists(c_conf, "from_resolution")) then
!      trunc = config_get_int(c_conf,"from_resolution")
!    endif
!
!    target_trunc = -1
!    if ( config_element_exists(c_conf, "to_resolution")) then
!      target_trunc = config_get_int(c_conf,"to_resolution")
!    endif
!
!    call interpolator_set_grid(self%attr, trunc, target_trunc);
!    call interpolator_delete_mptab(self%attr)
!    if ( self%attr%is_adjoint) then
!      call interpolator_setup_ad(self%attr)
!      call interpolator_make_mptab_ad(self%attr)
!    else
!      call interpolator_setup(self%attr)
!      call interpolator_make_mptab(self%attr)
!    endif

  end subroutine interpolator_set_c
  ! ------------------------------------------------------------------------------

  subroutine interpolator_set_vector_c(c_self, c_conf) &
    & bind(c,name='interpolator_set_vector_f90')

    implicit none
    type(c_ptr)    , intent(in)    :: c_self
    type(c_ptr)    , intent(in)    :: c_conf

    type(attr_interp)     , pointer       :: self
    real(kind=jprb)                :: vec_lat, vec_lon

    call c_f_pointer(c_self,self)
!    vec_lat = config_get_real(c_conf,"latitude_degree")*rpi/180.0
!    vec_lon = config_get_real(c_conf,"longitude_degree")*rpi/180.0
!
!    call interpolator_set_vector(self%attr, vec_lat, vec_lon);
!    call interpolator_delete_mptab(self%attr)
!    call interpolator_make_mptab(self%attr)

  end subroutine interpolator_set_vector_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_interpolate_fields_c(c_self, c_conf, c_xin, c_xout) &
    & bind(c,name='interpolator_interpolate_fields_f90')

    implicit none
    type(c_ptr)    , intent(in)    :: c_self
    type(c_ptr)    , intent(in)    :: c_conf
    type(c_ptr)    , intent(inout) :: c_xin
    type(c_ptr)    , intent(inout) :: c_xout

    type(attr_interp)     , pointer       :: self
    type(fields)   , pointer       :: xin
    type(fields)   , pointer       :: xout

    integer(kind=jpim)             :: param(10),npar,ipar

    call c_f_pointer(c_self,self)
    call c_f_pointer(c_xin,xin)
    call c_f_pointer(c_xout,xout)

!    npar=0
!    if ( config_element_exists(c_conf, "all")) then
!      npar=5
!      do ipar=1,npar
!         param(ipar)=ipar
!      enddo
!    endif
!    if ( config_element_exists(c_conf, "wind")) then
!      npar=npar+1
!      param(npar)=1
!      npar=npar+1
!      param(npar)=2
!    endif
!    if ( config_element_exists(c_conf, "temperature")) then
!      npar=npar+1
!      param(npar)=3
!    endif
!    if ( config_element_exists(c_conf, "humidity")) then
!      npar=npar+1
!      param(npar)=4
!    endif
!    if ( config_element_exists(c_conf, "pressure")) then
!      npar=npar+1
!      param(npar)=5
!    endif
!    if ( self%attr%is_adjoint ) then
!      call interpolator_interpolate_fields_ad(self%attr, xin, param(1:npar), xout);
!    else
!      call interpolator_interpolate_fields(self%attr, xin, param(1:npar), xout);
!    endif

  end subroutine interpolator_interpolate_fields_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_self_add_c(c_self, c_x) &
    & bind(c,name='interpolator_self_add_f90')

    implicit none
    type(c_ptr)    , intent(inout) :: c_self
    type(c_ptr)    , intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    type(fields)   , pointer       :: x


    call c_f_pointer(c_self,self)
    call c_f_pointer(c_x,x)

!    if ( self%attr%is_interpolator_trigo) then
!      call interpolator_self_add2(self%attr, x);
!    else
!      call interpolator_self_add(self%attr, x);
!    endif
!    call interpolator_delete_mptab(self%attr)
!    call interpolator_make_mptab(self%attr)

  end subroutine interpolator_self_add_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_self_sub_c(c_self, c_x) &
    & bind(c,name='interpolator_self_sub_f90')

    implicit none
    type(c_ptr)    , intent(inout) :: c_self
    type(c_ptr)    , intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    type(fields)   , pointer       :: x


    call c_f_pointer(c_self,self)
    call c_f_pointer(c_x,x)

!    if ( self%attr%is_interpolator_trigo) then
!      call interpolator_self_sub2(self%attr, x);
!    else
!      call interpolator_self_sub(self%attr, x);
!    endif
!    call interpolator_delete_mptab(self%attr)
!    call interpolator_make_mptab(self%attr)

  end subroutine interpolator_self_sub_c

    ! ------------------------------------------------------------------------------

  subroutine interpolator_smooth_c(c_self, c_x) &
    & bind(c,name='interpolator_smooth_f90')

    implicit none
    type(c_ptr)    , intent(inout) :: c_self
    type(c_ptr)    , intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    type(fields)   , pointer       :: x


    call c_f_pointer(c_self,self)
    call c_f_pointer(c_x,x)

!    call interpolator_smooth(self%attr, x);

  end subroutine interpolator_smooth_c

    ! ------------------------------------------------------------------------------

  subroutine interpolator_save_c(c_self, c_x) &
    & bind(c,name='interpolator_save_f90')

    implicit none
    type(c_ptr)    , intent(inout) :: c_self
    type(c_ptr)    , intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    type(fields)   , pointer       :: x


    call c_f_pointer(c_self,self)
    call c_f_pointer(c_x,x)

!    call interpolator_save(self%attr, x);

  end subroutine interpolator_save_c

    ! ------------------------------------------------------------------------------

  subroutine interpolator_read_c(c_self, c_x) &
    & bind(c,name='interpolator_read_f90')

    implicit none
    type(c_ptr)    , intent(inout) :: c_self
    type(c_ptr)    , intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    type(fields)   , pointer       :: x

    call c_f_pointer(c_self,self)
    call c_f_pointer(c_x,x)

!    call interpolator_read(self%attr, x);
!    call interpolator_delete_mptab(self%attr)
!    if ( self%attr%is_adjoint) then
!      call interpolator_make_mptab_ad(self%attr)
!    else
!      call interpolator_make_mptab(self%attr)
!    endif

  end subroutine interpolator_read_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_write_c(c_self, c_conf) &
    & bind(c,name='interpolator_write_f90')

    implicit none
    type(c_ptr)   , intent(inout) :: c_self
    type(c_ptr)   , intent(in)    :: c_conf

    type(attr_interp) , pointer   :: self
    character(len=400)            :: filename
    integer                       :: ilev

    call c_f_pointer(c_self,self)
!    filename = config_get_string(c_conf,len(filename),"filename")
!    ilev = config_get_int(c_conf,"level")
!    call interpolator_write_geopoint(self%attr, ilev, filename)

  end subroutine interpolator_write_c

end module interpolator_interface
