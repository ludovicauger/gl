      SUBROUTINE write_obsmap(
     $     log_io, 
     $     obs, dim1_obs, max_number_of_obs,
     $     ddr)
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs(dim1_obs, max_number_of_obs)
      real, intent(in)     :: ddr(:)
      END SUBROUTINE write_obsmap
