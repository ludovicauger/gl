      SUBROUTINE read_bufr(
     $     log_io,
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     global_nobs, k_obs)
      implicit none
      integer, intent(in)  ::
     $     log_io,
     $     bufrnobs
      integer, intent(inout) :: bufrlength
      INTEGER, intent(out) :: BUFR_INPUT_ARRAY(:)
      INTEGER, intent(out) :: BUFR_INPUT_PTR(bufrnobs)
      INTEGER, intent(out) :: BUFR_INPUT_LEN(bufrnobs)
      INTEGER, intent(out), OPTIONAL :: global_nobs
      INTEGER, intent(out), OPTIONAL :: k_obs
      END SUBROUTINE read_bufr
