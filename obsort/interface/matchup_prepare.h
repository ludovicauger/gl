      SUBROUTINE matchup_prepare(     
     $     log_io, 
     $     CCMA_FLAG,
     $     cmalength, CMA_INPUT_ARRAY,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, global_nobs,
     $     input)
      implicit none
      integer, intent(in) ::
     $     log_io,
     $     cmalength, cmanobs,
     $     dim1_obs, global_nobs
      logical, intent(in) ::  CCMA_FLAG
      REAL,    intent(in) ::  CMA_INPUT_ARRAY(:)
      INTEGER, intent(out)::  obs(dim1_obs, global_nobs)
      INTEGER, intent(in) ::  k_obs
      integer, intent(in), OPTIONAL :: input
      END SUBROUTINE matchup_prepare
