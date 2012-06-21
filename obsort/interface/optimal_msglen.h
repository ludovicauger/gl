      SUBROUTINE optimal_msglen(log_io, 
     $     MAX_MSGLEN, proposed_len,
     $     old_len)
      implicit none
      integer, intent(in)    :: log_io, proposed_len
      integer, intent(inout) :: MAX_MSGLEN
      integer, intent(out)   :: old_len
      END SUBROUTINE optimal_msglen
