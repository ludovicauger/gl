      SUBROUTINE obs_matchup(
     $     log_io,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, max_number_of_obs,
     $     obs_Ecma, dim1_obs_Ecma, Ecmanobs)
      implicit none
      integer, intent(in)    :: log_io, cmanobs
      integer, intent(in)    :: dim1_obs, k_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs,max_number_of_obs)
      integer, intent(in)    ::          dim1_obs_Ecma, Ecmanobs
      integer, intent(inout) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
      END SUBROUTINE obs_matchup
