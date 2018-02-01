module ifsobs_abort_mod
   use mpl_module, only : mpl_abort, mpl_myrank, mpl_nproc

   implicit none

contains

   subroutine ifsobs_abort()

      write(0,*) "Aborting."
      call mpl_abort()
!      call exit(1)

   end subroutine ifsobs_abort


end module ifsobs_abort_mod
