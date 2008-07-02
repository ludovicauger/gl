Interface
Subroutine rttov_calcbt_tl( &
      & nchannels,       &! in
      & channels,        &! in
      & coeffs,          &! in
      & rad,             &! in
      & rad_tl          ) 
  Use rttov_const, Only :     &
        & sensor_id_po        
  Use rttov_types, only : &
        & rttov_coef     ,&
        & radiance_type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent(in)         :: nchannels
  Integer(Kind=jpim), Intent(in)         :: channels(nchannels)
  Type(rttov_coef),    Intent(in)    :: coeffs
  Type(radiance_Type), Intent(in)    :: rad  ! rad%total rad%clear
  Type(radiance_Type), Intent(inout) :: rad_tl
End Subroutine
End Interface
