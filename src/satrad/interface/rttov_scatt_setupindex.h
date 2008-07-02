Interface
subroutine rttov_scatt_setupindex (&
  & nprofiles,  &  ! number of profiles
  & n_chan,     &  ! number of channels 
  & coef,       &  ! coef structure read in from rttov coef file
  & nchannels,  &  ! number of calculated channels
  & channels,   &  ! channel numbers
  & lprofiles,  &  ! array, profile number for each "channel"
  & frequencies)   ! array, frequency number for each "channel"
use parkind1,    only : jpim, jprb
use rttov_const, only : npolar_compute
use rttov_types, only : rttov_coef   
implicit none
integer (kind=jpim), intent ( in) :: nprofiles
integer (kind=jpim), intent ( in) :: n_chan 
type   (rttov_coef), intent ( in) :: coef 
integer (kind=jpim), intent ( in) :: nchannels
integer (kind=jpim), intent (out), dimension (nchannels) :: channels  
integer (kind=jpim), intent (out), dimension (nchannels) :: lprofiles   
integer (kind=jpim), intent (out), dimension (nchannels) :: frequencies
End Subroutine
End Interface
