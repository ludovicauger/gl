module FullPosIFS_interface

  !> Interfaces to be called from C++ for Fortran handling of fullpos objects
  ! ------------------------------------------------------------------------------

  use fullpos
  use pm_linked_list_mod


  implicit none

  ! A derived type to hold private attributes
  type fullpos_attr
    character(len=:), allocatable :: clnamelist
    type(tfpos)    :: yfpos
    type(tfpdata)  :: yfpdata
  end type fullpos_attr

  type(pm_linked_list) :: fullpos_list

  private
  public :: get_fullpos

contains

  ! ------------------------------------------------------------------------------
  subroutine fullpos_create_c(c_self, c_conf) &
    & bind(c,name='ifs_fullpos_create_f90')
    use iso_c_binding
    use fckit_configuration_module
    use fullpos_oops_mod

    implicit none
    integer(kind=c_int), intent(inout) :: c_self
    type(c_ptr), intent(in)    :: c_conf

    type(fullpos_attr) :: template
    type(fullpos_attr), pointer :: self
    type(fckit_configuration) :: yconfig

    call fullpos_list%add(c_self,template)
    self=>get_fullpos(c_self)

    yconfig = fckit_configuration(c_conf)
    if (.not.yconfig%get( "namelist" , self%clnamelist )) then
      call abor1('fullpos_create_c : namelist missing in config')
    endif

    return
  end subroutine fullpos_create_c

  ! ------------------------------------------------------------------------------
  subroutine fullpos_setup_c(c_self, c_field) &
    & bind(c,name='ifs_fullpos_setup_f90')
    use iso_c_binding
    use fields_mod
    use fields_list_mod
    use fullpos_oops_mod

    implicit none
    integer(kind=c_int), intent(in) :: c_self
    integer(kind=c_int), intent(in) :: c_field

    type(fullpos_attr),   pointer :: self
    class(*),             pointer :: this_field

    self=>get_fullpos(c_self)
    call fields_list%get(c_field, this_field)

    select type(field => this_field)
      class is (fields)

      call fp_setup(field%state_model,self%yfpos,field,cdnam=self%clnamelist)

      class default
      call abor1('ifs_fullpos_process_c : unexpected field type ')
    end select

    return
  end subroutine fullpos_setup_c

  ! ------------------------------------------------------------------------------

  subroutine fullpos_delete_c(c_self) bind(c,name='ifs_fullpos_delete_f90')
    use iso_c_binding
    use fullpos_oops_mod

    implicit none
    integer(kind=c_int), intent(inout) :: c_self
    type(fullpos_attr), pointer :: self

    self=>get_fullpos(c_self)
    call fp_delete(self%yfpos,self%yfpdata)
    call fullpos_list%remove(c_self)
    c_self = 0

    return
  end subroutine fullpos_delete_c

  ! ------------------------------------------------------------------------------

  subroutine ifs_fullpos_process_c(c_self, c_field, istep ) bind(c,name='ifs_fullpos_process_f90')
    use iso_c_binding
    use fullpos_oops_mod
    use fields_mod
    use fields_list_mod
    use parkind1, only : jpim

    implicit none
    integer(kind=c_int), intent(in)    :: c_self
    integer(kind=c_int), intent(in)    :: c_field
    integer(c_int),      intent(in)    :: istep

    integer(kind=jpim) :: jstep

    type(fullpos_attr),  pointer :: self
    class(*),            pointer :: this_field

    self=>get_fullpos(c_self)
    call fields_list%get(c_field, this_field)

    select type(field => this_field)
      class is (fields)

      jstep = istep / field%state_model%yrml_gconf%yrrip%tstep
      call fp_process(field%state_model,self%yfpos,self%yfpdata,field,jstep,klag=0)

      class default
      call abor1('ifs_fullpos_process_c : unexpected field type ')
    end select

  end subroutine ifs_fullpos_process_c


  ! ------------------------------------------------------------------------------
  function  get_fullpos(c_self)
    use iso_c_binding
    integer(kind=c_int), intent(in) :: c_self
    type(fullpos_attr),pointer ::  get_fullpos
    class(*),pointer :: this=>null()

    call fullpos_list%get(c_self,this)
    select type(self => this)
      type is (fullpos_attr)
      get_fullpos=>self
      class default
      call abor1('get_fullpos : unexpected type ')
    end select

  end function get_fullpos

! ------------------------------------------------------------------------------
end module FullPosIFS_interface
