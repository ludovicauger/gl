module hacks

#ifdef ALADIN

  use iso_c_binding, only : c_int, c_char, c_null_char
  interface
     function setenv(var, value, iovwr) bind(C) result(iret)
       import :: c_char, c_int
       character(kind=c_char), dimension(*) :: var
       character(kind=c_char), dimension(*) :: value
       integer(kind=c_int) :: iovwr, iret
     end function setenv
  end interface

contains

  subroutine c_drhook_not_mpi()
    character(len=31), parameter :: myvar = 'DR_HOOK_ASSERT_MPI_INITIALIZED'//c_null_char
    character(len=2), parameter :: myval = '0'//c_null_char
    integer :: myovwr = 1
    integer :: myret
    myret = setenv(myvar,myval,myovwr)
    if (myret /= 0) then
       write(*,*) 'WARNING: setenv returned: ',myret
    endif
  end subroutine c_drhook_not_mpi

#endif

end module hacks
