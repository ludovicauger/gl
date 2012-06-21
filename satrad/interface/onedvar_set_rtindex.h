INTERFACE
 subroutine onedvar_set_rtindex (nprofiles, kchan_obs, kobs_chan, coef,&
 & nfrequencies, nchannels,&
 & lprofiles, lsprofiles,&
 & channels, frequencies, polarisations, emissivity) 
 use parkind1 , only: jpim, jprb
 use rttov_types, only : rttov_coef
 integer (kind=jpim), intent ( in) :: nprofiles, kchan_obs
 integer (kind=jpim), intent ( in) :: nfrequencies, nchannels
 type (rttov_coef), intent ( in) :: coef
 integer (kind=jpim), intent ( in), dimension (kchan_obs) :: kobs_chan
 integer (kind=jpim), intent (out), dimension (nfrequencies) :: lprofiles
 integer (kind=jpim), intent (out), dimension (nchannels) :: lsprofiles
 integer (kind=jpim), intent (out), dimension (nchannels,3) :: polarisations
 real (kind=jprb), intent (out), dimension (nchannels) :: emissivity
 integer (kind=jpim), intent (out), dimension (nfrequencies) :: channels
 integer (kind=jpim), intent (out), dimension (nchannels) :: frequencies
 end subroutine onedvar_set_rtindex
END INTERFACE
