!> Interfaces to be called from C++ for Fortran handling of model fields
module interpolator_interface

  use parkind1             , only : jprb, jpim
  use yomcst               , only : rpi
  use geometry_mod         , only : geometry

  use iso_c_binding
  use config_mod
  use interpolator_mod
  use interpolator_ad_mod
  use fields_mod
  use fields_base_mod
  use fields_list_mod
  use vars_list_mod
  use pm_linked_list_mod
  use geometry_mod
  use geometry_interface_mod
  use variables_mod

  implicit none

  type attr_interp
    type(t_interpol)       :: attr
  end type attr_interp

  private
  type(pm_linked_list) :: interpolator_list

  public :: get_interpolator

! ------------------------------------------------------------------------------
contains

  ! ------------------------------------------------------------------------------
  subroutine interpolator_new_c(c_self, c_conf, c_xx) &
    & bind(c,name='interpolator_new_f90')

    implicit none
    integer(kind=c_int) , intent(inout) :: c_self
    type(c_ptr)         , intent(in)    :: c_conf
    integer(kind=c_int) , intent(inout) :: c_xx

    type(attr_interp)   , pointer       :: self
    type(attr_interp)                   :: template
    class(*)            , pointer       :: this_xx=>null()

    call interpolator_list%add(c_self,template)
    self=>get_interpolator(c_self)

    call fields_list%get(c_xx, this_xx)
    select type(xx => this_xx)
    class is (fields_base)
      self%attr%g0=>xx%geom
      self%attr%g1=>xx%geom
    class default
      call abor1('interpolator_new_c : unexpected type ')
    end select

    self%attr%is_3d=.true.
    if ( config_element_exists(c_conf, "grid_2d")) then
      self%attr%is_3d = .false.
    endif
    call interpolator_new(self%attr)
    if ( config_element_exists(c_conf, "id_interpol")) then
      self%attr%id_interpol = config_get_int(c_conf,"id_interpol")
    endif
    if ( config_element_exists(c_conf, "filter")) then
      self%attr%filter = config_get_int(c_conf,"filter")
    endif
    if ( config_element_exists(c_conf, "trigo")) then
      self%attr%is_interpolator_trigo = .true.
    endif

    call interpolator_setup(self%attr)

  end subroutine interpolator_new_c
  ! ------------------------------------------------------------------------------
  subroutine interpolator_ad_new_c(c_self, c_conf, c_xx) &
    & bind(c,name='interpolator_ad_new_f90')

    implicit none
    integer(kind=c_int) , intent(inout) :: c_self
    type(c_ptr)         , intent(in)    :: c_conf
    integer(kind=c_int) , intent(inout) :: c_xx

    type(attr_interp)   , pointer       :: self
    class(*)            , pointer       :: this_xx=>null()
    type(attr_interp)                   :: template

    call interpolator_list%add(c_self,template)
    self=>get_interpolator(c_self)

    call fields_list%get(c_xx, this_xx)
    select type(xx => this_xx)
    class is (fields_base)
      self%attr%g0=>xx%geom
      self%attr%g1=>xx%geom
    class default
      call abor1('interpolator_new_c : unexpected type ')
    end select

    self%attr%is_3d=.true.
    if ( config_element_exists(c_conf, "grid_2d")) then
      self%attr%is_3d = .false.
    endif
    call interpolator_new(self%attr)
    if ( config_element_exists(c_conf, "id_interpol")) then
      self%attr%id_interpol = config_get_int(c_conf,"id_interpol")
    endif
    if ( config_element_exists(c_conf, "filter")) then
      self%attr%filter = config_get_int(c_conf,"filter")
    endif
    if ( config_element_exists(c_conf, "trigo")) then
      self%attr%is_interpolator_trigo = .true.
    endif

    call interpolator_setup_ad(self%attr)

  end subroutine interpolator_ad_new_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_2geos_new_c(c_self, c_conf, c_xx, c_geo) &
    & bind(c,name='interpolator_2geos_new_f90')

    implicit none
    integer(kind=c_int) , intent(inout) :: c_self
    type(c_ptr)         , intent(in)    :: c_conf
    integer(kind=c_int) , intent(inout) :: c_xx
    integer(kind=c_int), intent(in)     :: c_geo

    type(geometry)     , pointer        :: geo
    type(attr_interp)   , pointer       :: self
    type(attr_interp)                   :: template
    class(*)            , pointer       :: this_xx=>null()

    geo=>get_geometry(c_geo)
    call interpolator_list%add(c_self,template)
    self=>get_interpolator(c_self)

    call fields_list%get(c_xx, this_xx)
    select type(xx => this_xx)
    class is (fields_base)
      self%attr%g0=>geo
      self%attr%g1=>xx%geom
    class default
      call abor1('interpolator_new_c : unexpected type ')
    end select

    self%attr%is_3d=.true.
    if ( config_element_exists(c_conf, "grid_2d")) then
      self%attr%is_3d = .false.
    endif
    if ( config_element_exists(c_conf, "id_interpol")) then
      self%attr%id_interpol = config_get_int(c_conf,"id_interpol")
    endif

    call interpolator_new(self%attr)
    call interpolator_set_grid(self%attr)
    call interpolator_setup(self%attr)
    call interpolator_make_mptab(self%attr)

  end subroutine interpolator_2geos_new_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_2geos_ad_new_c(c_self, c_conf, c_xx, c_geo) &
    & bind(c,name='interpolator_2geos_ad_new_f90')

    implicit none
    integer(kind=c_int) , intent(inout) :: c_self
    type(c_ptr)         , intent(in)    :: c_conf
    integer(kind=c_int) , intent(inout) :: c_xx
    integer(kind=c_int), intent(in)     :: c_geo

    type(geometry)      , pointer       :: geo
    type(attr_interp)   , pointer       :: self
    class(*)            , pointer       :: this_xx=>null()
    type(attr_interp)                   :: template

    geo=>get_geometry(c_geo)
    call interpolator_list%add(c_self,template)
    self=>get_interpolator(c_self)

    call fields_list%get(c_xx, this_xx)
    select type(xx => this_xx)
    class is (fields_base)
      self%attr%g0=>geo
      self%attr%g1=>xx%geom
    class default
      call abor1('interpolator_new_c : unexpected type ')
    end select

    self%attr%is_3d=.true.
    if ( config_element_exists(c_conf, "grid_2d")) then
      self%attr%is_3d = .false.
    endif
    if ( config_element_exists(c_conf, "id_interpol")) then
      self%attr%id_interpol = config_get_int(c_conf,"id_interpol")
    endif

    call interpolator_new(self%attr)
    call interpolator_set_grid(self%attr)
    call interpolator_setup_ad(self%attr)
    call interpolator_make_mptab_ad(self%attr)

  end subroutine interpolator_2geos_ad_new_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_delete_c(c_self) &
    & bind(c,name='interpolator_delete_f90')

    integer(kind=c_int)   , intent(inout) :: c_self
    type(attr_interp), pointer :: self

    self=>get_interpolator(c_self)
    ! TODO:
    ! call delete_interpolator(self)
    call interpolator_list%remove(c_self)
    c_self = 0

    return
  end subroutine interpolator_delete_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_new_copy_c(c_self, c_other) &
    & bind(c,name='interpolator_new_copy_f90')

    implicit none
    integer(kind=c_int)   , intent(inout) :: c_self
    integer(kind=c_int)   , intent(inout) :: c_other

    type(attr_interp)    , pointer   :: self
    type(attr_interp)    , pointer   :: other
    type(attr_interp)                :: template

    call interpolator_list%add(c_self,template)
    self=>get_interpolator(c_self)
    other=>get_interpolator(c_other)
    call interpolator_copy(self%attr, other%attr)

  end subroutine interpolator_new_copy_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_copy_c(c_self, c_other) &
    & bind(c,name='interpolator_copy_f90')

    implicit none
    integer(kind=c_int)  , intent(inout) :: c_self
    integer(kind=c_int)  , intent(inout) :: c_other

    type(attr_interp)    , pointer       :: self
    type(attr_interp)    , pointer       :: other

    self=>get_interpolator(c_self)
    other=>get_interpolator(c_other)
    call interpolator_copy(self%attr, other%attr)
    if ( self%attr%is_adjoint .neqv. other%attr%is_adjoint) then
      call interpolator_delete_mptab(self%attr)
      if ( self%attr%is_adjoint) then
        call interpolator_make_mptab_ad(self%attr)
      else
        call interpolator_make_mptab(self%attr)
      endif
    endif

  end subroutine interpolator_copy_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_set_c(c_self, c_geo_in, c_geo_out) &
    & bind(c,name='interpolator_set_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(in)    :: c_geo_in
    integer(kind=c_int), intent(in)    :: c_geo_out

    type(attr_interp)  , pointer       :: self

    self=>get_interpolator(c_self)

    call interpolator_set_grid(self%attr);
    call interpolator_delete_mptab(self%attr)
    if ( self%attr%is_adjoint) then
      call interpolator_setup_ad(self%attr)
      call interpolator_make_mptab_ad(self%attr)
    else
      call interpolator_setup(self%attr)
      call interpolator_make_mptab(self%attr)
    endif

  end subroutine interpolator_set_c
  ! ------------------------------------------------------------------------------

  subroutine interpolator_set_vector_c(c_self, c_conf) &
    & bind(c,name='interpolator_set_vector_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    type(c_ptr)        , intent(in)    :: c_conf

    type(attr_interp)     , pointer       :: self
    real(kind=jprb)                :: vec_lat, vec_lon

    self=>get_interpolator(c_self)
    vec_lat = config_get_real(c_conf,"latitude_degree")*rpi/180.0
    vec_lon = config_get_real(c_conf,"longitude_degree")*rpi/180.0

    call interpolator_set_vector(self%attr, vec_lat, vec_lon);
    call interpolator_delete_mptab(self%attr)
    call interpolator_make_mptab(self%attr)

  end subroutine interpolator_set_vector_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_interpolate_fields_c(c_self, c_vars, c_xin, c_xout) &
    & bind(c,name='interpolator_interpolate_fields_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(in)    :: c_vars !< List of variables
    integer(kind=c_int), intent(inout) :: c_xin
    integer(kind=c_int), intent(inout) :: c_xout

    type(attr_interp)  , pointer       :: self
    class(*)           , pointer       :: this_xin=>null()
    class(*)           , pointer       :: this_xout=>null()
    class(variables)   , pointer       :: vars

    self=>get_interpolator(c_self)
    vars=>get_vars(c_vars)

    call fields_list%get(c_xin,this_xin)
    call fields_list%get(c_xout,this_xout)

    select type(xin => this_xin)
    class is (fields_base)
      select type(xout => this_xout)
      class is (fields_base)
        if ( self%attr%is_adjoint ) then
          call interpolator_interpolate_fields_ad(self%attr, xin, vars%fieldids, xout);
        else
          call interpolator_interpolate_fields(self%attr, xin, vars%fieldids, xout);
        endif
      class default
        call abor1('interpolator_interpolate_fields_c : unexpected type ')
      end select
    class default
      call abor1('interpolator_interpolate_fields_c : unexpected type ')
    end select

  end subroutine interpolator_interpolate_fields_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_self_add_c(c_self, c_x) &
    & bind(c,name='interpolator_self_add_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    class(*)          , pointer       :: this_xx=>null()

    self=>get_interpolator(c_self)
    call fields_list%get(c_x,this_xx)
    select type(xx => this_xx)
    type is (fields)
      if ( self%attr%is_interpolator_trigo) then
        call interpolator_self_add2(self%attr, xx);
      else
        call interpolator_self_add(self%attr, xx);
      endif
    class default
      call abor1('interpolator_self_add_c : unexpected type ')
    end select

    call interpolator_delete_mptab(self%attr)
    call interpolator_make_mptab(self%attr)

  end subroutine interpolator_self_add_c

  ! ------------------------------------------------------------------------------

  subroutine interpolator_self_sub_c(c_self, c_x) &
    & bind(c,name='interpolator_self_sub_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    class(*)          , pointer       :: this_xx=>null()

    self=>get_interpolator(c_self)

    call fields_list%get(c_x,this_xx)
    select type(xx => this_xx)
    type is (fields)
      if ( self%attr%is_interpolator_trigo) then
        call interpolator_self_sub2(self%attr, xx);
      else
        call interpolator_self_sub(self%attr, xx);
      endif
    class default
      call abor1('interpolator_self_sub_c : unexpected type ')
    end select

    call interpolator_delete_mptab(self%attr)
    call interpolator_make_mptab(self%attr)

  end subroutine interpolator_self_sub_c

    ! ------------------------------------------------------------------------------

  subroutine interpolator_smooth_c(c_self, c_x) &
    & bind(c,name='interpolator_smooth_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    class(*)          , pointer       :: this_xx=>null()

    self=>get_interpolator(c_self)
    call fields_list%get(c_x, this_xx)
    select type(xx => this_xx)
    type is (fields)
      call interpolator_smooth(self%attr, xx);
    class default
      call abor1('interpolator_smooth_c : unexpected type ')
    end select

  end subroutine interpolator_smooth_c

    ! ------------------------------------------------------------------------------

  subroutine interpolator_save_c(c_self, c_x) &
    & bind(c,name='interpolator_save_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    class(*)          , pointer       :: this_xx=>null()

    self=>get_interpolator(c_self)
    call fields_list%get(c_x, this_xx)
    select type(xx => this_xx)
    class is (fields_base)
      call interpolator_save(self%attr, xx);
    class default
      call abor1('interpolator_save_c : unexpected type ')
    end select

  end subroutine interpolator_save_c

    ! ------------------------------------------------------------------------------

  subroutine interpolator_read_c(c_self, c_x) &
    & bind(c,name='interpolator_read_f90')

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(inout) :: c_x

    type(attr_interp) , pointer       :: self
    class(*)          , pointer       :: this_xx=>null()

    self=>get_interpolator(c_self)
    call fields_list%get(c_x,this_xx)
    select type(x => this_xx)
    class is (fields_base)
      call interpolator_read(self%attr, x);
      call interpolator_delete_mptab(self%attr)
      if ( self%attr%is_adjoint) then
        call interpolator_make_mptab_ad(self%attr)
      else
        call interpolator_make_mptab(self%attr)
      endif
    class default
      call abor1('interpolator_read_c : unexpected type ')
    end select

  end subroutine interpolator_read_c

  ! ------------------------------------------------------------------------------
  subroutine interpolator_write_c(c_self, c_conf) &
    & bind(c,name='interpolator_write_f90')

    implicit none
    integer(kind=c_int), intent(inout) :: c_self
    type(c_ptr)        , intent(in)    :: c_conf

    type(attr_interp) , pointer   :: self
    character(len=400)            :: filename
    integer                       :: ilev

    self=>get_interpolator(c_self)
    filename = config_get_string(c_conf,len(filename),"filename")
    ilev = config_get_int(c_conf,"level")
    call interpolator_write_geopoint(self%attr, ilev, filename)

  end subroutine interpolator_write_c

  ! ------------------------------------------------------------------------------
  function  get_interpolator(c_self)
    integer(kind=c_int), intent(in) :: c_self
    type(attr_interp),pointer ::  get_interpolator
    class(*),pointer :: this=>null()

    call interpolator_list%get(c_self,this)
    select type(self => this)
    type is (attr_interp)
      get_interpolator=>self
    class default
      call abor1('get_interpolator : unexpected type ')
    end select

  end function get_interpolator

end module interpolator_interface
