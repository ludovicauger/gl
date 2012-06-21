INTERFACE
 subroutine onedvar_set_rtindex (nprofiles, n1dchannels, nchannels, nfrequencies, nbtout, coef,&
 & polarisations, frequencies, emissivity) 
 use parkind1 , only: jpim, jprb
 use rttov_types, only : rttov_coef
 integer (kind=jpim), intent ( in) :: nprofiles, n1dchannels, nchannels, nfrequencies, nbtout
 integer (kind=jpim), intent (out), dimension (nchannels,3) :: polarisations
 integer (kind=jpim), intent (out), dimension (nbtout) :: frequencies
 real (kind=jprb), intent (out), dimension (nchannels) :: emissivity
 type (rttov_coef), intent ( in) :: coef
 end subroutine onedvar_set_rtindex
END INTERFACE
