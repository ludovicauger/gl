      SUBROUTINE vmatchup_prepare(     
     $     log_io, 
     $     cmanobs,
     $     CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     obs_vcma, dim1_obs, global_nobs)
      implicit none
      integer, intent(in) ::
     $     log_io,
     $     cmanobs,
     $     dim1_obs, global_nobs
      REAL,    intent(in) ::  CMA_INPUT_ARRAY(:)
      INTEGER, intent(in) ::  CMA_INPUT_PTR(:)
      INTEGER, intent(out)::  obs_vcma(dim1_obs, global_nobs)
      END SUBROUTINE vmatchup_prepare
