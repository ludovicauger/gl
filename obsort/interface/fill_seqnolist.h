      SUBROUTINE fill_seqnolist(log_io, 
     $     list_length, bufrnobs, bufrlength,
     $     obs_seqno_offset,
     $     bufr_in)
      implicit none
      integer, intent(in)       :: log_io
      integer, intent(in)       :: 
     $     list_length, bufrnobs, bufrlength
      integer, intent(inout)    :: obs_seqno_offset
      integer, intent(in), OPTIONAL :: bufr_in(:)
      END SUBROUTINE fill_seqnolist
