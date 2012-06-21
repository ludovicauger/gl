      SUBROUTINE expand_string(
     $     myproc,              ! %p
     $     nproc,               ! %n
     $     timestep,            ! %t
     $     max_timestep,
     $     s,                   ! %s
     $     n)
      implicit none
      integer, intent(in)          :: myproc, nproc
      integer, intent(in)          :: timestep, max_timestep
      integer, intent(in)          :: n
      character*(*), intent(inout) :: s(n)
      END SUBROUTINE expand_string
