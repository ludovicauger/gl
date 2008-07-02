Interface
Subroutine rttov_calcrad_basic( &
      & nchannels,      &! in
      & channels,       &! in
      & coeffs,         &! in
      & tb,             &! in
      & rad )            ! out

  ! Imported Type Definitions:
  Use rttov_types, Only : &
        & rttov_coef     

  Use parkind1, Only : jpim     ,jprb

  Implicit None

  !subroutine arguments:
  Type(rttov_coef),   Intent(in)   :: coeffs   ! coefficients (Planck)
  Integer(Kind=jpim), Intent(in)   :: nchannels  ! Number of processed radiances
  Integer(Kind=jpim), Intent(in)   :: channels(nchannels)  ! Array of channel indices.
  Real(Kind=jprb), Intent(in) :: tb(nchannels)  ! Input brightness temperatures
  Real(Kind=jprb), Intent(out) :: rad(nchannels)  ! Output radiance

End Subroutine rttov_calcrad_basic
End Interface
