      SUBROUTINE read_cma(
     $     log_io,
     $     LD_INPUT_PTR, LD_PER_PROC, LD_PRINT_REFTIMES,
     $     first_file, last_file,
     $     ddrlength,
     $     cmalength, cmanobs,
     $     CMA_DDRS, CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     global_nobs, k_obs)
      implicit none
      integer, intent(in)  ::
     $     log_io,
     $     ddrlength,
     $     cmalength, cmanobs
      logical, intent(in)  :: 
     $     LD_INPUT_PTR, LD_PER_PROC, LD_PRINT_REFTIMES
      integer, intent(in)  :: first_file, last_file
      REAL, intent(out)    :: CMA_DDRS(:, 0:)
      REAL, intent(out)    :: CMA_INPUT_ARRAY(:)
      INTEGER, intent(out) :: CMA_INPUT_PTR(cmanobs)
      integer, intent(out) :: global_nobs, k_obs
      END SUBROUTINE read_cma
