module normmatrix_interface_mod
  !> Interfaces to be called from C++ for handling
  use iso_c_binding
  use config_mod
  use norm_matrix_mod
  use pm_linked_list_mod
  implicit none
  save

  type(pm_linked_list) :: normmatrix_list

  private
  public :: get_normmatrix

contains

  ! ------------------------------------------------------------------------------

  subroutine ifs_norm_matrix_create_c(c_self, c_conf) bind(c,name='ifs_norm_matrix_create_f90')
    use fckit_configuration_module
    use fckit_log_module, only : log

    implicit none

    integer(kind=c_int),intent(inout) :: c_self
    type(c_ptr)        ,intent(in)    :: c_conf  !< Configuration

    type(norm_matrix) :: template
    type(norm_matrix), pointer :: self
    character(len=:),allocatable :: clnamelist
    type(fckit_configuration) :: yconfig

    yconfig = fckit_configuration(c_conf)
    if(.not.yconfig%get("namelist",clnamelist)) call abor1('ifs_norm_matrix_create_c : namelist name missing')
    call log%info('ifs_norm_matrix_create_c: namelists will be read from '//clnamelist)

    call normmatrix_list%add(c_self,template)
    self=>get_normmatrix(c_self)
    call norm_matrix_setup(self,clnamelist)

  end subroutine ifs_norm_matrix_create_c

  ! ------------------------------------------------------------------------------

  subroutine ifs_norm_matrix_mult_c(c_self, c_xx) bind(c,name='ifs_norm_matrix_mult_f90')
    use fields_base_mod
    use fields_list_mod

    implicit none
    integer(kind=c_int), intent(in) :: c_self
    integer(kind=c_int), intent(in) :: c_xx

    type(norm_matrix), pointer :: self
    class(*),pointer :: this_xx=>null()

    call fields_list%get(c_xx, this_xx)
    self=>get_normmatrix(c_self)
    select type(xx => this_xx)
      class is (fields_base)
      call norm_matrix_mult(self, xx)
      class default
      call abor1('ifs_norm_matrix_mult_c : unexpected type ')
    end select

  end subroutine ifs_norm_matrix_mult_c

  ! ------------------------------------------------------------------------------
  function  get_normmatrix(c_self)
    integer(kind=c_int), intent(in) :: c_self
    type(norm_matrix),pointer ::  get_normmatrix
    class(*),pointer :: this=>null()

    call normmatrix_list%get(c_self,this)
    select type(self => this)
      type is (norm_matrix)
      get_normmatrix=>self
      class default
      call abor1('get_normmatrix : unexpected type ')
    end select

  end function get_normmatrix
! ------------------------------------------------------------------------------
end module normmatrix_interface_mod
