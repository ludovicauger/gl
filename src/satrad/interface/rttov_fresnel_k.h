Interface
       subroutine rttov_fresnel_k(                      &
       & nchannels,                                       &
       & channels,                                        &
       & nprofiles,                                       &
       & lprofiles,                                       &
       & profiles,                                        &
       & coef,                                            &
       & sunglint,                                        &
       & sunglint_k,                                      &
       & fresnrefl,                                       &
       & fresnrefl_k) 
  Use rttov_const, Only : &
        & pi           ,  &
        & surftype_land, &
        & surftype_seaice,&
        & surftype_sea,   &
        & watertype_fresh_water, &
        & watertype_ocean_water 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      Use rttov_types, Only :   &
      & profile_Type         ,   &
      & rttov_coef           ,   &
      & sunglint_type 
      Use parkind1   , Only :   &
     & jpim,jprb 
USE PARKIND1  ,ONLY : JPRB
      IMPLICIT NONE
       integer(Kind=jpim), intent(in) :: nchannels
       integer(Kind=jpim), intent(in) :: nprofiles
       integer(Kind=jpim), intent(in) :: lprofiles(nchannels)
       integer(Kind=jpim), intent(in) :: channels(nchannels)
       type(profile_type)    ,intent(in)   :: profiles  (nprofiles)
       type(sunglint_type),intent(in)      :: sunglint  (nprofiles)
       type(sunglint_type),intent(inout)   :: sunglint_k(nchannels)
       type(rttov_coef)      ,intent(in)   :: coef
       Real   (Kind=jprb)    ,intent(in)   :: fresnrefl (nchannels)
       Real   (Kind=jprb), intent(in):: fresnrefl_k(nchannels)
End Subroutine
End Interface
