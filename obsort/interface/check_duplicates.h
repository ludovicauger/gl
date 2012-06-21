      SUBROUTINE check_duplicates(log_io,
     $     name, key,
     $     obs, dim1_obs, max_number_of_obs,
     $     duplicates_exist)
      implicit none
      integer, intent(in) :: log_io
      character*(*), intent(in) :: name
      integer, intent(in) :: key
      integer, intent(in) :: dim1_obs, max_number_of_obs
      integer, intent(in) :: obs(dim1_obs, max_number_of_obs)
      logical, intent(out):: duplicates_exist
      END SUBROUTINE check_duplicates
