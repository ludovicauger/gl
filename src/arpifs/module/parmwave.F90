module parmwave

use parkind1, only: jpim, jprb

implicit none

save

integer (kind=jpim), parameter :: nmax_chan = 24  ! max number of channels allowed
integer (kind=jpim), parameter :: nmwave_diag = 7 ! number of diagnostics variables

real (kind=jprb), parameter :: rmissing_angle= -999.0_JPRB

end module parmwave
