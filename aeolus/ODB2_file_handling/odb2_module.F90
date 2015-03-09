module odb2_module
  !  #[ documentation
  ! A wrapper module to keep all genuine  ODB-2 related code
  ! in one place to make it easier to maintain.  There will
  ! also be a dummy odb2_module so that all the interfaces
  ! can continue to be tested in the L2B software 
  ! in a environment which does not have ECMWF's O2B-2 libraries.
  !
  ! Written by: M. Rennie, ECMWF
  !  #]
  !  #[ Modifications
  !   25 May 2012  M. Rennie   Initial version
  !   28-Nov-2012  J. de Kloe  add aliasses for kind definitons
  !                            and fix folding marks
  !   04-Feb-2013  M. Rennie   Add option to write ODB_STRING
  !   12-Feb-2014  J. de Kloe  remove invalid ncolumns initialisation
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.

  !ODB 2 modules, available at ECMWF
  USE, intrinsic :: iso_c_binding    !works in PGF compiler
  USE odb_c_binding

  !  #]  
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! since "USE, intrinsic :: iso_c_binding" is fortran95 syntax and not
  ! available on all fortran90 comilers, rename these kind definitions
  ! to allow defining dummy replacements:

  integer, parameter :: ODB_C_CHAR   = C_CHAR
  integer, parameter :: ODB_C_INT    = C_INT
  integer, parameter :: ODB_C_DOUBLE = C_DOUBLE
  ! or would this also work?
  !USE, intrinsic :: iso_c_binding, only: ODB_C_CHAR   => C_CHAR
  !USE, intrinsic :: iso_c_binding, only: ODB_C_INT    => C_INT
  !USE, intrinsic :: iso_c_binding, only: ODB_C_DOUBLE => C_DOUBLE

  ! a structure to be passed in the main program subroutines
  TYPE ODB2_type

    character(kind=C_CHAR, len=128) :: filename
    TYPE(C_PTR)  :: odb_handle, odb_it

    !make sure reals defined first, then integers, then bitfield
    integer :: nreal        !no. of real columns 
    integer :: ninteger     !no. of integer columns
    integer :: nbitfield    !no. of bitfield columns
    integer :: nstring      !no. of string columns
    integer(kind=4) :: ncolumns   ! total no. of odb columns to write
    integer(kind=C_INT)     :: c_ncolumns ! =2 init here is not allowed in F90
    character(len=128), dimension(50) :: column_names
    character(len=128), dimension(50) :: bitfield_names
    character(len=128), dimension(50) :: bitfield_vals

    real(kind=C_DOUBLE), dimension(50) :: one_row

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
    
   ! local variables
    integer(kind=C_INT) :: cerr
    integer, parameter  :: max_varlen = 128
    character(kind=C_CHAR, len=max_varlen)        :: config = C_NULL_CHAR
    character(kind=C_CHAR, len=max_varlen)        :: outputfile =".odb"//achar(0)
    integer(kind=C_INT)                           :: itype, c_ncolumns
    character(len=100)                            :: expver="test"//achar(0)
    integer                                       :: i, col_count

    !----------------
    ! ODB-2 setup
    !----------------

    call odb_start()
    c_ncolumns = ODB_settings%ncolumns
    ODB_settings%odb_handle = odb_write_new(config, cerr)

    if (cerr /=0) print *, 'Error in odb_write_new'
  
    outputfile = trim(ODB_settings%filename)//trim(outputfile)
    ODB_settings%odb_it = odb_write_iterator_new(ODB_settings%odb_handle, outputfile, cerr);

    if (cerr /=0) print *, 'Error in odb_write_iterator_new'

    cerr = odb_write_set_no_of_columns(ODB_settings%odb_it, ODB_settings%ncolumns)

    if (cerr /=0) print *, 'Error in odb_write_set_no_of_columns'

    !First loop over number of real columns to set up the column names
    col_count=0
    do i=1,ODB_settings%nreal
      
      cerr = odb_write_set_column(ODB_settings%odb_it, col_count,  ODB_REAL, &
                                  trim(ODB_settings%column_names(col_count+1))//achar(0))

      if (cerr /=0) print *, 'Error in odb_write_set_column for reals'
      col_count=col_count+1
    end do

    !Second loop over number of integer columns to set up the column names
    do i=1,ODB_settings%ninteger

      cerr = odb_write_set_column(ODB_settings%odb_it, col_count,  ODB_INTEGER, &
                                  trim(ODB_settings%column_names(col_count+1))//achar(0))

      if (cerr /=0) print *, 'Error in odb_write_set_column for integers'
      col_count=col_count+1
    end do

    !Third loop over number of string columns to set up the column names
    do i=1,ODB_settings%nstring

      cerr = odb_write_set_column(ODB_settings%odb_it, col_count,  ODB_STRING, &
                                  trim(ODB_settings%column_names(col_count+1))//achar(0))

      if (cerr /=0) print *, 'Error in odb_write_set_column for strings'
      col_count=col_count+1
    end do

    !Fourth loop over number of bitfield columns to set up the column names
    do i=1,ODB_settings%nbitfield

      cerr = odb_write_set_bitfield(ODB_settings%odb_it, col_count,  ODB_BITFIELD, &
                                  trim(ODB_settings%column_names(col_count+1))//achar(0), &
                                  trim(ODB_settings%bitfield_names(i))//achar(0), &
                                  trim(ODB_settings%bitfield_vals(i))//achar(0))

      if (cerr /=0) print *, 'Error in odb_write_set_bitfield'
      col_count=col_count+1
    end do

    cerr = odb_write_header(ODB_settings%odb_it)
    if (cerr /=0) print *, 'Error in odb_write_header'

    odb_error = cerr

  end subroutine ODB2_write_setup
    !  #]
  subroutine ODB2_write_row(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

   ! local variables
    integer(kind=C_INT) :: cerr
    integer(kind=C_INT) :: c_ncolumns


    c_ncolumns = ODB_settings%ncolumns
    ! write one row of odb2
    cerr = odb_write_set_next_row(ODB_settings%odb_it, ODB_settings%one_row(1:c_ncolumns), c_ncolumns)
    if (cerr /=0) print *, 'Error in odb_write_set_next_row'

    odb_error =cerr

  end subroutine ODB2_write_row
    !  #]
  subroutine ODB2_write_close(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

   ! local variables
    integer(kind=C_INT) :: cerr

    !close the ODB-2 file
    cerr = odb_write_iterator_delete(ODB_settings%odb_it)
    if (cerr /=0) print *, 'Error in odb_write_iterator_delete'

    cerr = odb_write_delete(ODB_settings%odb_handle)
    if (cerr /=0) print *, 'Error in odb_write_delete'

    odb_error =cerr

  end subroutine ODB2_write_close
    !  #]
  subroutine ODB2_read_setup(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

    ! local variables
    integer(kind=C_INT) :: cerr
    integer, parameter  :: max_varlen = 128
    character(kind=C_CHAR, len=max_varlen)        :: config = C_NULL_CHAR
    character(kind=C_CHAR, len=max_varlen)        :: inputfile =".odb"//achar(0)
    type(C_PTR)                                   :: ptr_colname
    character(kind=C_CHAR,len=1), dimension(:), pointer :: f_ptr_colname
    character(len=max_varlen)                     :: colname

    call odb_start()
    ODB_settings%odb_handle = odb_read_new(config, cerr)
    if (cerr /=0) print *, 'Error in odb_read_new'

    inputfile = trim(ODB_settings%filename)//trim(inputfile)
    ODB_settings%odb_it = odb_read_iterator_new(ODB_settings%odb_handle, inputfile, cerr)
    if (cerr /=0) print *, 'Error in odb_read_iterator_new'

    !no. of columns in the odb
    ODB_settings%c_ncolumns = 2 ! init
    cerr = odb_read_get_no_of_columns(ODB_settings%odb_it, ODB_settings%c_ncolumns)
    if (cerr /=0) print *, 'Error in odb_read_get_no_of_columns'

    odb_error =cerr

  end subroutine ODB2_read_setup
    !  #]
  subroutine ODB2_read_row(ODB_settings, odb_error)
    !  #[
    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

   ! local variables
    integer(kind=C_INT) :: cerr
    integer(kind=C_INT) :: newdataset

    cerr = odb_read_get_next_row(ODB_settings%odb_it, ODB_settings%c_ncolumns, &
                                 ODB_settings%one_row(1:ODB_settings%c_ncolumns), &
                                 newdataset)
    if (cerr /=0) print *, 'Error in odb_read_get_next_row'

    odb_error =cerr

  end subroutine ODB2_read_row

  subroutine ODB2_read_close(ODB_settings, odb_error)

    TYPE(ODB2_type), intent(inout) :: ODB_settings
    integer, intent(out) :: odb_error

    ! local variables
    integer(kind=C_INT) :: cerr

    cerr = odb_read_iterator_delete(ODB_settings%odb_it)
    if (cerr /=0) print *, 'Error in odb_read_iterator_delete'

    cerr = odb_read_delete(ODB_settings%odb_handle)
    if (cerr /=0) print *, 'Error in odb_read_delete'

    odb_error =cerr

  end subroutine ODB2_read_close
    !  #]
  !---------------------------------
end module odb2_module
