module changeofvariable_interface_mod
  !> Interfaces to be called from C++ for handling
  use iso_c_binding
  use config_mod
  use envar_tools_mod
  use pm_linked_list_mod
  implicit none
  save

  type(pm_linked_list) :: changeofvariable_list

  private
  public :: get_changeofvariable

contains

  ! ------------------------------------------------------------------------------

  subroutine ifs_change_of_variable_create_c(c_self, c_conf) bind(c,name='ifs_change_of_variable_create_f90')

    implicit none
    integer(kind=c_int),intent(inout) :: c_self
    type(c_ptr)        ,intent(in)    :: c_conf  !< Configuration

    type(change_of_variable) :: template
    type(change_of_variable), pointer :: self

    call changeofvariable_list%add(c_self,template)
    self=>get_changeofvariable(c_self)

    self%l_chgt_ps=config_element_exists(c_conf, "apply_to_lnsp").and.&
     & config_get_int(c_conf, "apply_to_lnsp")==1
    self%l_chgt_wind=config_element_exists(c_conf, "apply_to_wind").and.&
     & config_get_int(c_conf, "apply_to_wind")==1

  end subroutine ifs_change_of_variable_create_c

  ! ------------------------------------------------------------------------------

  subroutine ifs_change_of_variable_mult_c(c_self, c_xx) bind(c,name='ifs_change_of_variable_mult_f90')
    use fields_base_mod
    use fields_list_mod

    implicit none
    integer(kind=c_int), intent(in) :: c_self
    integer(kind=c_int), intent(in) :: c_xx

    type(change_of_variable), pointer :: self
    class(*),pointer :: this_xx=>null()

    call fields_list%get(c_xx, this_xx)
    self=>get_changeofvariable(c_self)
    select type(xx => this_xx)
      class is (fields_base)
      call change_of_variable_mult(self, xx)
      class default
      call abor1('ifs_change_of_variable_mult_c : unexpected type ')
    end select

  end subroutine ifs_change_of_variable_mult_c

  ! ------------------------------------------------------------------------------

  subroutine ifs_change_of_variable_invmult_ad_c(c_self, c_xx) bind(c,name='ifs_change_of_variable_invmult_ad_f90')
    use fields_base_mod
    use fields_list_mod

    implicit none
    integer(kind=c_int), intent(in) :: c_self
    integer(kind=c_int), intent(in) :: c_xx

    type(change_of_variable), pointer :: self
    class(*),pointer :: this_xx=>null()

    call fields_list%get(c_xx, this_xx)
    self=>get_changeofvariable(c_self)
    select type(xx => this_xx)
      class is (fields_base)
      call change_of_variable_invmult_ad(self, xx)
      class default
      call abor1('ifs_change_of_variable_mult_ad_c : unexpected type ')
    end select

  end subroutine ifs_change_of_variable_invmult_ad_c

      ! ------------------------------------------------------------------------------

  subroutine ifs_change_of_variable_invmult_c(c_self, c_xx) bind(c,name='ifs_change_of_variable_invmult_f90')
    use fields_base_mod
    use fields_list_mod

    implicit none
    integer(kind=c_int), intent(in) :: c_self
    integer(kind=c_int), intent(in) :: c_xx

    type(change_of_variable), pointer :: self
    class(*),pointer :: this_xx=>null()

    call fields_list%get(c_xx, this_xx)
    self=>get_changeofvariable(c_self)
    select type(xx => this_xx)
      class is (fields_base)
      call change_of_variable_invmult(self, xx)
      class default
      call abor1('ifs_change_of_variable_invmult_c : unexpected type ')
    end select

  end subroutine ifs_change_of_variable_invmult_c

  ! ------------------------------------------------------------------------------
  function  get_changeofvariable(c_self)
    integer(kind=c_int), intent(in) :: c_self
    type(change_of_variable),pointer ::  get_changeofvariable
    class(*),pointer :: this=>null()

    call changeofvariable_list%get(c_self,this)
    select type(self => this)
      type is (change_of_variable)
      get_changeofvariable=>self
      class default
      call abor1('get_changeofvariable : unexpected type ')
    end select

  end function get_changeofvariable

! ------------------------------------------------------------------------------
end module changeofvariable_interface_mod
