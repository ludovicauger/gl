module parmwave

use parkind1, only: jpim, jprb

implicit none

save

integer (kind=jpim), parameter :: nchan_ssmi =  7    ! number of SSM/I channels
integer (kind=jpim), parameter :: nmwave_3dx = 12    ! 3D input/output field dimension
integer (kind=jpim), parameter :: nmwave_2dx = 14    ! 2D input/output field dimension
integer (kind=jpim), parameter :: nmwave_3dy = 10    ! 3D output field dimension


end module parmwave
