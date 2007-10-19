Interface
!
Subroutine rttov_calcbt_skin( &
          nfrequencies, & ! in
          nchannels, & ! in
          channels,  & ! in
          polarisations,  & ! in
          coeffs,    & ! in
          sk,    &
	  skbt) ! inout 
  Use rttov_types, Only : &
       rttov_coef        ,&
       radiance_Type

  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent(in)  :: nfrequencies
  Integer(Kind=jpim), Intent(in)  :: nchannels
  Integer(Kind=jpim), Intent(in)  :: channels(nfrequencies)
  Integer(Kind=jpim), Intent(in)  :: polarisations(nchannels,3)
  Type(rttov_coef),    Intent(in)    :: coeffs             ! Coefficients 
  Real(Kind=JPRB), Intent(inout) :: sk(nchannels)! Array of channel indices.
  Real(Kind=JPRB), Intent(out) :: skbt(nchannels)! Array of channel indices.

End Subroutine rttov_calcbt_skin
End Interface
