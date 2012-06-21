Interface
      SUBROUTINE RTTOV_LOCPAT_K(                                               &
     & NCHANNELS,                                                               &
     & NPROFILES,                                                               &
     & LPROFILES,                                                               &
     & PROFILES,                                                                &
     & PROFILES_K,                                                              &
     & AUX,                                                                     &
     & COEF,                                                                    &
     & ANGLES,                                                                  &
     & RAYTRACING,                                                              &
     & RAYTRACING_K) 
      Use rttov_const, Only :   &
      & deg2rad       ,   &
      & D1            ,    &!Coefficients used in the dispersion equation for the refractive index of air. 
      & D2            ,    &! /                /                   /
      & D3            ,    &! /                /                   /
      & D4            ,    &! /                /                   /
      & D5            ,    &! /                /                   /
      & DCO2          ,    &!Coeff used to compute correction factor to the dispersion equn to account for CO2.
      & ED1           ,    &!Coefficients used in the Edlen equation
      & ED2           ,    &! /                /                   /
      & ED3           ,    &! /                /                   /
      & ED4           ,    &! /                /                   /
      & EW1           ,    &!Coefs used in the corrn factor to the Edlen equn to get refractive index of moist air.
      & EW2           ,    &! /                /                   /
      & HTOP          ,    &!Pressure conversion factor from hPa to Pa
      & CTOM          ,    &!Wave-number conversion factor from 1/cm to 1/micron
      & WAVER         ,    &!Average wavelenght of the infrared spectrum
      & RGC           ,   &
      & MAIR          ,    &!Dry air molecular weight
      & MH2O          ,    &!Water molecular weight
      & FLATT         ,    &!Flattening of the Earth
      & EQRAD         ,    &!Equatorial radius of the earth          [km]
      & OMEGA         ,    &!Angular velocity of the Earth        [rad/s]
      & GRAVE         ,    &!Normal gravity at equator            [m/s^2]
      & T0            ,    &
      & lgradp 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      Use rttov_types, Only :   &
      & rttov_coef           ,   &
      & profile_aux          ,   &
      & profile_Type         ,   &
      & geometry_Type        ,   &
      & raytracing_type 
      Use parkind1   , Only :   &
     & jpim,jprb 
       IMPLICIT NONE
      INTEGER(Kind=jpim),  INTENT(IN) :: NPROFILES
      INTEGER(Kind=jpim),  INTENT(IN) :: NCHANNELS
      INTEGER(KIND=JPIM)   ,INTENT(IN)    :: LPROFILES(NCHANNELS)
      TYPE(PROFILE_TYPE)   ,INTENT(IN)    :: PROFILES(NPROFILES)   ! Atmospheric profiles
      TYPE(PROFILE_TYPE)   ,INTENT(INOUT) :: PROFILES_K(NCHANNELS)! Atmospheric profiles
      TYPE(PROFILE_AUX)    ,INTENT(IN)    :: AUX(NPROFILES)
      TYPE(GEOMETRY_TYPE)  ,INTENT(IN)    :: ANGLES  (NPROFILES)   ! angles
      TYPE(RTTOV_COEF   )  ,INTENT(IN)    :: COEF
      TYPE(RAYTRACING_TYPE),INTENT(IN)   :: RAYTRACING
      TYPE(RAYTRACING_TYPE),INTENT(INOUT) :: RAYTRACING_K
End Subroutine
End Interface
