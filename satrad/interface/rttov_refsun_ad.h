Interface
      subroutine rttov_refsun_ad(                                              &
      nprofiles,                                                               &
      profiles,                                                                &
      profiles_ad ,                                                            &
      coef,                                                                    &
      aux,                                                                     &
      sunglint,                                                                &
      sunglint_ad,                                                             &
      raytracing,                                                              &
      raytracing_ad)
  Use rttov_const, Only : &
       & deg2rad      , &
       & pi           , &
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
     &jpim,jprb
USE PARKIND1  ,ONLY : JPRB
      IMPLICIT NONE
      integer(Kind=jpim), intent(in):: nprofiles           ! Number of processed profiles
      type(profile_type)    ,intent(in)   :: profiles     (nprofiles)
      type(profile_type)    ,intent(inout):: profiles_ad  (nprofiles)
      type(profile_aux)     ,intent(in)   :: aux          (nprofiles)
      type(raytracing_type) ,intent(in)   :: raytracing
      type(raytracing_type) ,intent(inout):: raytracing_ad
      type(sunglint_type)   ,intent(in)   :: sunglint  (nprofiles)
      type(sunglint_type)   ,intent(inout):: sunglint_ad(nprofiles)
      Type(rttov_coef)      ,Intent(in)   :: coef
End Subroutine
End Interface
