Interface
      subroutine rttov_fresnel_ad(                                             &
      & nchannels,                                                               &
      & channels,                                                                &
      & nprofiles,                                                               &
      & lprofiles,                                                               &
      & profiles,                                                                &
      & coef,                                                                    &
      & sunglint,                                                                &
      & sunglint_ad,                                                             &
      & fresnrefl,                                                               &
      & fresnrefl_ad) 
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
      IMPLICIT NONE
       integer(Kind=jpim), intent(in):: nchannels
       integer(Kind=jpim), intent(in):: channels(nchannels)
       integer(Kind=jpim), intent(in):: nprofiles
       integer(Kind=jpim), intent(in):: lprofiles(nchannels)
      type(profile_type)    ,intent(in)   :: profiles   (nprofiles)
      type(sunglint_type),intent(in)      :: sunglint(nprofiles)
      type(sunglint_type),intent(inout)   :: sunglint_ad(nprofiles)
      type(rttov_coef)      ,intent(in)   :: coef
      Real   (Kind=jprb)    ,intent(in)   :: fresnrefl(nchannels)
      Real   (Kind=jprb), intent(in):: fresnrefl_ad(nchannels)
End Subroutine
End Interface
