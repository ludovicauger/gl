      SUBROUTINE sort_prepare(     
     $     log_io, 
     $     cmalength, CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, global_nobs)
      implicit none
      integer, intent(in) ::
     $     log_io,
     $     cmalength, cmanobs,
     $     dim1_obs, global_nobs
      REAL,    intent(in) ::  CMA_INPUT_ARRAY(:)
      INTEGER, intent(in) ::  CMA_INPUT_PTR(:)
      INTEGER, intent(out)::  obs(dim1_obs, global_nobs)
      INTEGER, intent(in) ::  k_obs
      END SUBROUTINE sort_prepare
