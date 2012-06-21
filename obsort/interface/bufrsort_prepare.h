      SUBROUTINE bufrsort_prepare(     
     $     log_io, 
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     num_cmplist, BUFR_CMPLIST,
     $     obs, dim1_obs, k_obs, global_nobs)
      implicit none
      integer, intent(in) ::
     $     log_io,
     $     dim1_obs, global_nobs
      integer, intent(in)  :: bufrlength, bufrnobs
      integer, intent(in)  :: BUFR_INPUT_ARRAY(:)
      integer, intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
      integer, intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
      integer, intent(in)  :: num_cmplist
      integer, intent(out) :: BUFR_CMPLIST(num_cmplist, bufrnobs)
      INTEGER, intent(out) :: obs(dim1_obs, global_nobs)
      INTEGER, intent(in)  :: k_obs
      END SUBROUTINE bufrsort_prepare
