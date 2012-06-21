      SUBROUTINE print_obs(log_io,
     I     nfirst_to_print,
     I     message,
     I     obs, dim1_obs, number_of_obs,
     I     title, is_hollerith)
      implicit none
      integer, intent(in) :: log_io
      integer, intent(in) :: nfirst_to_print
      character,intent(in):: message*(*)
      integer, intent(in) :: dim1_obs, number_of_obs
      integer, intent(in) :: obs(dim1_obs, number_of_obs)
      character*(*), intent(in), optional :: title(:)
      logical, intent(in), optional :: is_hollerith(:)
      END SUBROUTINE print_obs
