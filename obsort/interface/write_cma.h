      SUBROUTINE write_cma(
     $     log_io, 
     $     ddrlength, 
     $     cmalength,
     $     CMA_DDRS, CMA_OUTPUT_ARRAY)
      implicit none
      integer, intent(in) :: log_io, ddrlength, cmalength
      real,    intent(in) :: CMA_DDRS(:, 0:)
      real,    intent(in) :: CMA_OUTPUT_ARRAY(:)
      END SUBROUTINE write_cma
