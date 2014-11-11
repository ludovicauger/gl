module parsmos

use parkind1, only: jpim, jprb

! Author: Joaquin Munoz Sabater
! Parameters used for SMOS monitoring and data assimilation
!
! In order to avoid inconsistencies, check that these parameters are the same that those
! specified in /scripts/gen/presmos, in particular:
! NO_ANGLES should be equal to nang_max,
! INCIDENCE_ANGLE should be equal to nsmos_ang,
! DELTA should be equal to delta_ang
! NO_ANGLES should be equal to nang_max
! SIZE(POLARISATION) should be equal to npol_max

implicit none

save

integer (kind=jpim), parameter :: npol_max = 2             ! number of pols monitored
integer (kind=jpim), parameter :: nang_max = 6             ! number of angles monitored
integer (kind=jpim), parameter :: nsmos_max= nang_max*npol_max ! maximum number of assimilated observations per gp
real    (kind=jprb), dimension(nang_max), parameter :: nsmos_ang = (/ &
        & 10., 20., 30., 40., 50., 60. /)                        ! which angles monitored
real    (kind=jprb), parameter :: delta_ang = 0.5          ! offset for incidence angle
!real    (kind=jprb), parameter :: rlimit_sd = 10000.0_JPRB ! Grid point to obs maximum distance


end module parsmos
