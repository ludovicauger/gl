Interface
      Subroutine rttov_refsun_tl(                                              &
      nprofiles,                                                               &
      profiles,                                                                &
      profiles_tl,                                                             &
      coef,                                                                    &
      aux,                                                                     &
      sunglint,                                                                &
      sunglint_tl,                                                             &
      raytracing,                                                              &
      raytracing_tl)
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
      integer(kind=jpim), intent(in):: nprofiles           ! Number of processed profiles
      type(profile_type)    ,intent(in)   :: profiles   (nprofiles)
      type(profile_type)    ,intent(in)   :: profiles_tl(nprofiles)
      type(profile_aux)     ,intent(in)   :: aux        (nprofiles)
      type(raytracing_type) ,intent(in)   :: raytracing
      type(raytracing_type) ,intent(in)   :: raytracing_tl
      type(sunglint_type)   ,intent(in)   :: sunglint(nprofiles)
      type(sunglint_type)   ,intent(out)  :: sunglint_tl(nprofiles)
      Type(rttov_coef)      ,Intent(in)   :: coef 
End Subroutine
End Interface
