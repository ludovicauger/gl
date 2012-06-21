Interface
      subroutine rttov_refsun(                                                 &
      nprofiles,                                                               &
      profiles,                                                                &
      coef,                                                                    &
      aux,                                                                     &
      sunglint,                                                                &
      raytracing)                                                              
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
      type(profile_aux)     ,intent(in)   :: aux        (nprofiles)
      type(raytracing_type) ,intent(in)   :: raytracing
      type(sunglint_type)   ,intent(inout):: sunglint   (nprofiles)
      type(rttov_coef)      ,Intent(in)   :: coef 
End Subroutine
End Interface
