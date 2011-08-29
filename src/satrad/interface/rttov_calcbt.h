Interface
Subroutine rttov_calcbt( &
      & nchannels,      &! in
      & channels,       &! in
      & coeffs,         &! in
      & rad            ) ! inout 
  Use rttov_const, Only :     &
        & sensor_id_po        
  Use rttov_types, Only : &
        & rttov_coef        ,&
        & radiance_Type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),  Intent(in) :: nchannels          ! Number of processed radiances
  Integer(Kind=jpim),  Intent(in) :: channels(nchannels)! Array of channel indices.
  Type(rttov_coef),    Intent(in)    :: coeffs             ! Coefficients
  Type(radiance_Type), Intent(inout) :: rad       ! input radiances and output BT
End Subroutine
End Interface
