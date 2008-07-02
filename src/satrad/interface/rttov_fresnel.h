Interface
      subroutine rttov_fresnel(                                                &
      & nchannels,                                                               &
      & channels,                                                                &
      & nprofiles,                                                               &
      & lprofiles,                                                               &
      & profiles,                                                                &
      & coef,                                                                    &
      & sunglint,                                                             &
      & fresnrefl) 
  Use rttov_const, Only : &
        & pi           , &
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
      implicit none
       integer(Kind=jpim), intent(in):: nchannels
       integer(Kind=jpim), intent(in):: channels(nchannels)
       integer(Kind=jpim), intent(in):: nprofiles
       integer(Kind=jpim), intent(in):: lprofiles(nchannels)
      type(profile_type)    ,intent(in)   :: profiles(nprofiles)
      type(sunglint_type)   ,intent(inout):: sunglint(nprofiles)
      type(rttov_coef)      ,intent(in)   :: coef
      Real   (Kind=jprb), intent(out):: fresnrefl(nchannels) 
End Subroutine
End Interface
