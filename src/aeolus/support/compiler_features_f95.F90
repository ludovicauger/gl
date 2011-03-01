MODULE Compiler_Features
  !  #[ Description

  !---------------------------------------------------
  ! a module to manage all the compiler-dependent problems
  ! This one handles NAGWare Fortran
  ! When executing the Set_MakeOptions, the file Compiler_Features creates
  ! a link to this module.
  !
  ! NOTE: we currently have no machine to test this compiler
  !       so cannot be sure this version really works
  !---------------------------------------------------
  !    Written by:  Paul Poli.
  !    created:     15-09-2005
  !
  ! Modifications:
  !    03-Apr-2006 J de Kloe  added flush_aeolus(fileunit)
  !    12-May-2006 D. Tan     Null use of ParKind1 module
  !    16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !    29-Apr-2009 J. de Kloe added getenv_aeolus
  !
  !---------------------------------------------------

  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: i4_
  !  #]
  !  #[ Variables and parameters
  IMPLICIT NONE

  character(len=1), parameter :: tabchar = achar(9)
  character(len=1), parameter :: retchar = achar(13)
  character(len=1), parameter :: newline = achar(10)
  character(len=1), parameter :: bs = '\'

  !  #]
CONTAINS 
  !----------------------------------------
  function iargc_aeolus() result(nargs)
    !  #[
    ! Points to the routine which returns the number of arguments
    !  #[ modules used
    USE F90_UNIX_ENV, only: iargc
    !  #]
    integer :: nargs

    nargs = iargc()
    end function iargc_aeolus
    !  #]
  !--------------------------------
  subroutine getarg_aeolus(i_in,c_out)
    !  #[
    ! Returns the string of arguments in input
    !  #[ modules used
    USE F90_UNIX_ENV, only: getarg
    !  #]
    integer (i4_),    intent(in)  :: i_in
    character(len=*), intent(out) :: c_out

    call getarg(i_in,c_out)
    end subroutine getarg_aeolus
    !  #]
  !--------------------------------
  subroutine flush_aeolus(fileunit)
    !  #[
    integer :: fileunit

    ! remarks:
    ! the thin-layer requires the processor to flush the text written
    ! to the logs after EVERY message, to be sure it is not delayed.
    ! However, Fortran90 has no flush() function specified, and the next
    ! call is an extention to the standard. Therefore it may be necessary
    ! for some compilers to deactivate it, and do nothing, and thus violate
    ! the thin-layer requirements.
    ! Note also that is is not usefull to call the flush function in the
    ! c-runtime library (does it exist there?) since fortran may/will use
    ! some buffering, independent of the underlying c-code.

    ! flush() seems not available in NAGware f95, so do nothing
    !call flush(fileunit)

  end subroutine flush_aeolus
    !  #]
  !--------------------------------
  subroutine getenv_aeolus(name,value)
    !  #[
    ! Returns the value of the environment variable
    character(len=*), intent(in)  :: name
    character(len=*), intent(out) :: value
    !  #[ Interfaces
    ! specify explicit interface for the fortran extension getenv()
    interface
      subroutine getenv(name, value) !  system fortran routine
        character(len=*), intent(in)  :: name
        character(len=*), intent(out) :: value
      end subroutine getenv
    end interface
    !  #]

    call getenv(name,value)

  end subroutine getenv_aeolus
    !  #]
  !--------------------------------
END MODULE Compiler_Features

