module odb_module
  !  #[ documentation
  ! a dummy module to replace the ECMWF ODB_Module
  ! is case of standalone compilation, to allow the L2BP development
  ! team to check the interfaces to this module after each code change.
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Note that I do not have any detailed knowledge about the 
  ! real ODB_Module, and its interfaces.
  ! The current dummy module has been written to fit the ODB_module
  ! subroutines that are currently in use by the Fortran90 code in
  ! the external directory. I hope that will do for now.
  !
  !  #]
  !  #[ Modifications
  !   21-Apr-2009 J. de Kloe   Initial version

  !  #]
  !  #[ modules used
  use numerics, only: r8_
  !  #]
contains
  function ODB_init(myproc,nproc) result(iretcode)
    !  #[
    ! called from odb2ascii_aeolus_auxmet.F90
    ! and aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling example:
    ! iretcode = ODB_init(myproc=myproc,nproc=nproc)

    ! function parameters
    integer, intent(out) :: myproc   ! output
    integer, intent(out) :: nproc    ! output
    integer              :: iretcode ! result

    iretcode=0
    myproc=1
    nproc=1

  end function ODB_init
    !  #]
  function ODB_open(chdbname, mode, npools) result(ihandle)
    !  #[
    ! called from odb2ascii_aeolus_auxmet.F90
    ! and aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling examples:
    !ihandle = ODB_open(chdbname, 'READONLY', npools)
    !ihandle = ODB_open(chdbname, 'UNKNOWN', npools)

    ! function parameters
    integer,          intent(in) :: npools   ! input
    character(len=*), intent(in) :: chdbname ! input
    character(len=*), intent(in) :: mode     ! input
    integer                      :: ihandle  ! result

    ihandle=0

  end function ODB_open
    !  #]
  function ODB_addview(ihandle, chviewname) result(iretcode)
    !  #[
    ! called from odb2ascii_aeolus_auxmet.F90
    ! and aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling example:
    !iretcode = ODB_addview(ihandle, chviewname)

    ! function parameters
    integer,          intent(in) :: ihandle    ! input
    character(len=*), intent(in) :: chviewname ! input
    integer                      :: iretcode   ! result

    iretcode=0

  end function ODB_addview
    !  #]
  function ODB_select(ihandle, chviewname, nrows, ncols, poolno) &
       result(iretcode)
    !  #[
    ! called from odb2ascii_aeolus_auxmet.F90
    ! and aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling example:
    !iretcode = ODB_select(ihandle, chviewname, nrows, ncols, poolno=ipoolno)

    ! function parameters
    integer,          intent(in)  :: ihandle    ! input
    character(len=*), intent(in)  :: chviewname ! input
    integer,          intent(out) :: nrows      ! output
    integer,          intent(out) :: ncols      ! output
    integer,          intent(in)  :: poolno     ! input
    integer                       :: iretcode   ! result

    iretcode=0
    nrows=1
    ncols=1

  end function ODB_select
    !  #]
  function ODB_get(ihandle, chviewname, data, nrows, ncols, poolno) &
       result(iretcode)
    !  #[
    ! called from aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling example:
    !iretcode = ODB_get(ihandle,chviewname,data,nrows,ncols,poolno=ipoolno)

    ! function parameters
    integer,                   intent(in)  :: ihandle    ! input
    character(len=*),          intent(in)  :: chviewname ! input
    real(r8_), dimension(:,:), intent(out) :: data       ! output
    integer,                   intent(in)  :: nrows      ! input
    integer,                   intent(in)  :: ncols      ! input
    integer,                   intent(in)  :: poolno     ! input
    integer                              :: iretcode   ! result

    data(:,:) = 0._r8_
    iretcode = 0

  end function ODB_get
    !  #]
  function ODB_put(ihandle, chviewname, data, nrows, ncols, poolno) &
       result(iretcode)
    !  #[
    ! called from aeolus_auxmet_update_hdrflag.F90
    ! commented out from: aeolus_auxmet_flag_gaps.F90
    ! calling example:
    !iretcode = ODB_put(ihandle,chviewname,data,nrows,ncols,poolno=ipoolno)

    ! function parameters
    integer,                 intent(in) :: ihandle    ! input
    character(len=*),        intent(in) :: chviewname ! input
    real(8), dimension(:,:), intent(in) :: data       ! input
    integer,                 intent(in) :: nrows      ! input
    integer,                 intent(in) :: ncols      ! input
    integer,                 intent(in) :: poolno     ! input
    integer                             :: iretcode   ! result

    iretcode = 0

  end function ODB_put
    !  #]
  function ODB_cancel(ihandle, chviewname, poolno) result(iretcode)
    !  #[
    ! called from odb2ascii_aeolus_auxmet.F90
    ! and aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling example:
    !iretcode = ODB_cancel(ihandle, chviewname, poolno=ipoolno)

    ! function parameters
    integer,          intent(in) :: ihandle    ! input
    character(len=*), intent(in) :: chviewname ! input
    integer,          intent(in) :: poolno     ! input
    integer                      :: iretcode   ! result

    iretcode = 0

  end function ODB_cancel
    !  #]
  function ODB_close(ihandle,save) result(iretcode)
    !  #[
    ! called from odb2ascii_aeolus_auxmet.F90
    ! and aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling example:
    !iretcode = ODB_close(ihandle,save=.FALSE.)
    !iretcode = ODB_close(ihandle,save=.TRUE.)

    ! function parameters
    integer, intent(in) :: ihandle  ! input
    logical, intent(in) :: save     ! input
    integer             :: iretcode ! result

    ! NOTE: "save" is a reserved keyword in Fortran90.
    ! The use of this word as parameter name for this function
    ! may cause trouble for some compilers
    ! You might consider chaning it to something like do_save.

    iretcode = 0

  end function ODB_close
    !  #]
  function ODB_end() result(iretcode)
    !  #[
    ! called from odb2ascii_aeolus_auxmet.F90
    ! and aeolus_auxmet_update_hdrflag.F90
    ! and aeolus_auxmet_flag_gaps.F90
    ! calling example:
    !iretcode = ODB_end()

    ! function parameters
    integer :: iretcode ! result

    iretcode = 0

  end function ODB_end
    !  #]
end module odb_module
