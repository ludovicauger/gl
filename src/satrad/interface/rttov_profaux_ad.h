Interface
Subroutine rttov_profaux_ad( &
      & addclouds, &! in
      & prof,      &! in
      & prof_ad,   &! inout
      & coef,      &! in
      & aux,       &! in
      & aux_ad)     ! inout 
  Use rttov_const, Only : &
        & sensor_id_mw,     &! sensor id number for MW
        & sensor_id_po,     &! sensor id number for Polarimetric
        & dcoeff,           &! debye coefficients
        & lgradp 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type   ,&
        & profile_aux 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Logical,             Intent(in)    :: addclouds
  Type(profile_Type),  Intent(in)   :: prof
  Type(profile_Type),  Intent(inout):: prof_ad
  Type(rttov_coef)  ,  Intent(in)   :: coef
  Type(profile_aux) ,  Intent(in)   :: aux
  Type(profile_aux) ,  Intent(inout):: aux_ad
End Subroutine
End Interface
