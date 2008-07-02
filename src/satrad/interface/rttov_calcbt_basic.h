Interface
Subroutine rttov_calcbt_basic( &
      & nchannels,      &! in
      & channels,       &! in
      & coeffs,         &! in
      & rad,            &! in
      & tb            ) ! out 

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef   

  Use parkind1, Only : jpim     ,jprb

  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in) :: nchannels          ! Number of processed radiances
  Integer(Kind=jpim),  Intent(in) :: channels(nchannels)! Array of channel indices.
  Type(rttov_coef),    Intent(in)    :: coeffs          ! Coefficients
  Real(Kind=jprb), Intent(in) :: rad(nchannels)         ! input radiances 
  Real(Kind=jprb), Intent(out) :: tb(nchannels)         ! brightness temperature

End Subroutine rttov_calcbt_basic
End Interface
