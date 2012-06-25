module aeolus_mpi
  !  #[ documentation
  !
  ! A dummy module to:
  !   replace the mpi library when it is not available
  !
  ! created: by J. de Kloe
  !
  ! Modifications:
  !   28-Feb-2008 J. de Kloe initial version
  !   11-Mar-2008 J. de Kloe added MPI_Init, MPI_Bcast and some 
  !                          constant parameters
  !   30-Sep-2008 J. de Kloe added dummy prints to prevent complaints about
  !                          unused variables from the gfortran compiler
  !  #]
  !  #[ module parameters
  integer, parameter :: MPI_COMM_WORLD = -1
  integer, parameter :: MPI_SUCCESS    = 0
  integer, parameter :: MPI_INTEGER    = 1
  integer, parameter :: MPI_CHARACTER  = 2
  integer, parameter :: MPI_MAX_ERROR_STRING = 256
  !  #]
  !  #[ interface definition for MPI_Bcast
  interface MPI_Bcast
     module procedure MPI_Bcast_Character, &
                      MPI_Bcast_Integer
  end interface
  !  #]
contains
  !------------------------
  subroutine MPI_Init(mpi_error)
    !  #[
    integer, intent(out) :: mpi_error

    mpi_error     = MPI_SUCCESS

  end subroutine MPI_Init
    !  #]
  subroutine MPI_Finalize(mpi_error)
    !  #[
    integer, intent(out)  :: mpi_error
    mpi_error = MPI_SUCCESS

  end subroutine MPI_Finalize
    !  #]
  subroutine MPI_Comm_size(mpi_comm, mpi_num_procs, mpi_error)
    !  #[
    integer, intent(in)  :: mpi_comm
    integer, intent(out) :: mpi_num_procs, mpi_error

    mpi_num_procs = 1
    mpi_error     = MPI_SUCCESS

    if (mpi_num_procs .ne. 1) then
       ! some prints to prevent the compilers from complaining that
       ! this variable is never used. 
       print *,"mpi_comm=",mpi_comm
    end if

  end subroutine MPI_Comm_size
    !  #]
  subroutine MPI_Comm_rank(mpi_comm, mpi_id, mpi_error)
    !  #[
    integer, intent(in)  :: mpi_comm
    integer, intent(out) :: mpi_id, mpi_error

    ! the value of -1 signals to the user that 
    ! the dummy mpi module is used
    mpi_id    = -1
    mpi_error = MPI_SUCCESS

    if (mpi_id .ne. -1) then
       ! some prints to prevent the compilers from complaining that
       ! this variable is never used. 
       print *,"mpi_comm=",mpi_comm
    end if

  end subroutine MPI_Comm_rank
    !  #]
  subroutine MPI_Bcast_Character(databuffer, databuffersize, mpi_data_type, &
                                 mpi_id, mpi_comm, mpi_error)
    !  #[
    character, dimension(:), intent(inout) :: databuffer
    integer,                 intent(in)    :: databuffersize
    integer,                 intent(in)    :: mpi_data_type
    integer,                 intent(in)    :: mpi_id
    integer,                 intent(in)    :: mpi_comm
    integer,                 intent(out)   :: mpi_error

    mpi_error     = MPI_SUCCESS

    if (databuffersize .lt. 0) then
       ! some prints to prevent the compilers from complaining that
       ! these variables are never used. A negative buffersize condition 
       ! should never occur anyway, so they will never be printed.
       print *,"databuffer=",databuffer
       print *,"databuffersize=",databuffersize
       print *,"mpi_data_type=",mpi_data_type
       print *,"mpi_id=",mpi_id
       print *,"mpi_comm=",mpi_comm
       print *,"mpi_error=",mpi_error
    end if

  end subroutine MPI_Bcast_Character
    !  #]
  subroutine MPI_Bcast_Integer(databuffer, databuffersize, mpi_data_type, &
                               mpi_id, mpi_comm, mpi_error)
    !  #[
    integer, dimension(:), intent(inout) :: databuffer
    integer,               intent(in)    :: databuffersize
    integer,               intent(in)    :: mpi_data_type
    integer,               intent(in)    :: mpi_id
    integer,               intent(in)    :: mpi_comm
    integer,               intent(out)   :: mpi_error

    mpi_error     = MPI_SUCCESS

    if (databuffersize .lt. 0) then
       ! some prints to prevent the compilers from complaining that
       ! these variables are never used. A negative buffersize condition 
       ! should never occur anyway, so they will never be printed.
       print *,"databuffer=",databuffer
       print *,"databuffersize=",databuffersize
       print *,"mpi_data_type=",mpi_data_type
       print *,"mpi_id=",mpi_id
       print *,"mpi_comm=",mpi_comm
       print *,"mpi_error=",mpi_error
    end if

  end subroutine MPI_Bcast_Integer
    !  #]
  subroutine MPI_Error_string(mpi_error_in,mpi_error_text,&
                              mpi_error_text_len,mpi_error_out)
    !  #[
    integer,          intent(in)  :: mpi_error_in
    character(len=5), intent(out) :: mpi_error_text
    integer,          intent(out) :: mpi_error_text_len
    integer,          intent(out) :: mpi_error_out

    ! this print is just to prevent compilers from complaining that
    ! mpi_error_in is never used. This routine should never be called
    ! anyway, since all dummy MPI routines should always return successfully
    print *,"mpi_error_in=",mpi_error_in

    mpi_error_text = "dummy"
    mpi_error_text_len = len_trim(mpi_error_text)
    mpi_error_out  = MPI_SUCCESS

  end subroutine MPI_Error_string
    !  #]
  !------------------------
end module aeolus_mpi
