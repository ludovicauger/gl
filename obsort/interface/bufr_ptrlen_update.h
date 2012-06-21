      SUBROUTINE bufr_ptrlen_update(
     $     log_io,
     $     bufrnobs,
     $     BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     obs, dim1_obs, global_nobs)
      implicit none
      integer, intent(in)  :: log_io, dim1_obs, global_nobs
      integer, intent(in)  :: bufrnobs
      integer, intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
      integer, intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
      INTEGER, intent(inout) :: obs(dim1_obs, global_nobs)
      END SUBROUTINE bufr_ptrlen_update

