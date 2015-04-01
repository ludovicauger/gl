module odb2_module
  !  #[ documentation
  ! A dummy version of odb2_module.F90
  !
  ! Written by: M. Rennie, ECMWF
  !
  ! Modifications:
  !   25 May 2012  M. Rennie   Initial version
  !   28-Nov-2012  J. de Kloe  add some dummy kind definitions
  !   12-Feb-2014  J. de Kloe  add missing nstring member of ODB2_type
  !                            and remove invalid ncolumns initialisation
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.

  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! since "USE, intrinsic :: iso_c_binding" is fortran95 syntax and not
  ! available on all fortran90 comilers, this dummy module cannot use this and
  ! defines the following dummy replacements:
  integer, parameter :: ODB_C_CHAR   = 1
  integer, parameter :: ODB_C_INT    = 4
  integer, parameter :: ODB_C_DOUBLE = 4!8

  ! a structure to be passed in the main program subroutines
  TYPE ODB2_type

    character(kind=ODB_C_CHAR, len=128) :: filename
    integer  :: odb_handle, odb_it

    !make sure reals defined first, then integers, then bitfield
    integer :: nreal        !no. of real columns 
    integer :: ninteger     !no. of integer columns
    integer :: nbitfield    !no. of bitfield columns
    integer :: nstring      !no. of string columns
    integer(kind=4) :: ncolumns   ! total no. of odb columns to write
    integer(kind=ODB_C_INT) :: c_ncolumns ! =2 init here is not allowed in F90
    character(len=128), dimension(50) :: column_names
    character(len=128), dimension(50) :: bitfield_names
    character(len=128), dimension(50) :: bitfield_vals

    real(kind=ODB_C_DOUBLE), dimension(50) :: one_row

  END TYPE ODB2_type

  ! make all module contents private, unless explicitely stated otherwise
  private

  !  #]
  !  #[ Module interface
  public :: ODB2_write_setup, ODB2_write_row, ODB2_write_close, &
            ODB2_type, &
            ODB2_read_setup, ODB2_read_row, ODB2_read_close, &
            ODB_C_CHAR, ODB_C_INT, ODB_C_DOUBLE
  !  #]
contains
  !---------------------------------
  subroutine ODB2_write_setup(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error
    
    ODB_settings%filename ="dummy"
    odb_error = 0

  end subroutine ODB2_write_setup
    !  #]
  subroutine ODB2_write_row(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

    ODB_settings%filename ="dummy"
    odb_error =0

  end subroutine ODB2_write_row
    !  #]
  subroutine ODB2_write_close(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

    ODB_settings%filename ="dummy"
    odb_error =0

  end subroutine ODB2_write_close
    !  #]
  subroutine ODB2_read_setup(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

    ODB_settings%filename ="dummy"
    odb_error =0

  end subroutine ODB2_read_setup
    !  #]
  subroutine ODB2_read_row(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

    ODB_settings%filename ="dummy"
    odb_error =1

  end subroutine ODB2_read_row
    !  #]
  subroutine ODB2_read_close(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

    ODB_settings%filename ="dummy"
    odb_error =0

  end subroutine ODB2_read_close
    !  #]
  !---------------------------------
end module odb2_module
