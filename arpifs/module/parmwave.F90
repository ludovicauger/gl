module parmwave

use parkind1, only: jpim, jprb

implicit none

save

integer (kind=jpim), parameter :: nmax_chan = 24  ! max number of channels allowed

! Number of diagnostics variables: must be the 0.5 * JP_NMWAVE_DIAG in
! ifs/module/yomdb.F90 and 0.5 * $NUMRAINTBDIAG in odb/ddl/cma.h 
integer (kind=jpim), parameter :: nmwave_diag = 8 

real (kind=jprb), parameter :: rmissing_angle= -999.0_JPRB

real (kind=jprb), parameter :: zenangle_ssmi   = 53.1_JPRB ! SSM/I,SSMIS zenith angle
real (kind=jprb), parameter :: zenangle_amsre  = 55.2_JPRB ! AMSR-E zenith angle

end module parmwave
