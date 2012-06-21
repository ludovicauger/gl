      SUBROUTINE bufr_form_explist(log_io, 
     $     num_cmplist, new_bufrnobs,
     $     BUFR_OUTPUT_CMPLIST,
     $     nobs_from_bufr)
      implicit none
      integer, intent(in) :: log_io
      integer, intent(in) :: num_cmplist, new_bufrnobs
      integer, intent(in) :: 
     $     BUFR_OUTPUT_CMPLIST(num_cmplist, new_bufrnobs)
      integer, intent(out):: nobs_from_bufr
      END SUBROUTINE bufr_form_explist
