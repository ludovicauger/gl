      SUBROUTINE update_ddr(
     $     log_io, 
     $     update_timeslot_section,
     $     ddrlength, 
     $     cmalength, cmanobs,
     $     CMA_DDRS, CMA_ARRAY,
     $     mype)
      implicit none
      logical, intent(in) :: update_timeslot_section
      integer, intent(in) :: log_io, ddrlength, cmalength, cmanobs
      real,    intent(inout) :: CMA_DDRS(:, 0:)
      real,    intent(in) :: CMA_ARRAY(:)
      integer, intent(in) :: mype
      END SUBROUTINE update_ddr
