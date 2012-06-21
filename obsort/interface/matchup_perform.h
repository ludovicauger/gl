      SUBROUTINE matchup_perform(
     $     log_io, ddrlength,
     $     cmalength, cmanobs,
     $     CCMA_ARRAY,
     $     Ecmalength,  Ecmanobs,
     $     ECMA_ARRAY,
     $     obs_Ecma, dim1_obs_Ecma,
     $     input, output)
      implicit none
      integer, intent(in) :: log_io, ddrlength
      integer, intent(in) :: cmalength, cmanobs
      real, intent(in)    :: CCMA_ARRAY(:)
      integer, intent(in) :: Ecmalength
      real, intent(inout) :: ECMA_ARRAY(:)
      integer, intent(in) ::          dim1_obs_Ecma, Ecmanobs
      integer, intent(in) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
      integer, intent(in), OPTIONAL :: input, output
      END SUBROUTINE matchup_perform
