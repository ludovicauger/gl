      SUBROUTINE merge_clusters(
     $     along_what,
     $     log_io, key, np, proc_pos,
     $     obs, break_even, 
     $     nobs)
      implicit none
      character*(*), intent(in) :: along_what
      integer, intent(in)       :: log_io, key, np, proc_pos
      integer, intent(inout)    :: obs(:,:)
      integer, intent(inout)    :: break_even(np)
      integer, intent(inout)    :: nobs(np)
      END SUBROUTINE merge_clusters
