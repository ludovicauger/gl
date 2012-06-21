Interface
Subroutine rttov_profaux( &
      & addclouds, &! in
      & prof,      &! in
      & coef,      &! in
      & aux)        ! inout 
  Use rttov_const, Only : &
        & sensor_id_mw,     &! sensor id number for MW
        & sensor_id_po,     &! sensor id number for polarimetric
        & dcoeff             ! debye coefficients 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type   ,&
        & profile_aux 
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Logical,             Intent(in)    :: addclouds
  Type(profile_Type),  Intent(in)    :: prof  ! profile
  Type(rttov_coef)  ,  Intent(in)    :: coef  ! coefficients
  Type(profile_aux) ,  Intent(inout) :: aux   ! auxilary profile info
End Subroutine
End Interface
