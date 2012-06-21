Interface
      subroutine rttov_refsun_k(                                               &
      & nprofiles,                                                               &
      & channels,                                                                &
      & nchannels,                                                               &
      & lprofiles,                                                               &
      & profiles,                                                                &
      & profiles_k  ,                                                            &
      & coef,                                                                    &
      & aux,                                                                     &
      & sunglint,                                                                &
      & sunglint_k ,                                                             &
      & raytracing,                                                              &
      & raytracing_k ) 
 Use rttov_const, Only : &
        & deg2rad      , &
        & pi           ,  &
        & gravity      , &
        & surftype_land, &
        & surftype_seaice,&
        & surftype_sea 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      Use rttov_types, Only :   &
      & profile_aux          ,   &
      & profile_Type         ,   &
      & raytracing_type      ,   &
      & sunglint_type        ,   &
      & rttov_coef 
      Use parkind1   , Only :   &
     & jpim,jprb    
       IMPLICIT NONE
      integer(Kind=jpim), intent(in):: nprofiles           ! Number of processed profiles
      integer(Kind=jpim), intent(in):: nchannels
      integer(Kind=jpim), intent(in):: lprofiles(nchannels)
      integer(Kind=jpim), intent(in):: channels(nchannels)
      type(profile_type)    ,intent(in)   :: profiles     (nprofiles)
      type(profile_type)    ,intent(inout):: profiles_k   (nchannels)
      type(profile_aux)     ,intent(in)   :: aux          (nprofiles)
      type(raytracing_type) ,intent(in)   :: raytracing
      type(raytracing_type) ,intent(inout):: raytracing_k
      type(sunglint_type)   ,intent(in)   :: sunglint  (nprofiles)
      type(sunglint_type)   ,intent(inout):: sunglint_k(nchannels)
      Type(rttov_coef)      ,Intent(in)   :: coef
End Subroutine
End Interface
