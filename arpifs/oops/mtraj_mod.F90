!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Handle model configuration for the IFS model

module mtraj_mod

implicit none
private

public :: mtraj, traj_create, traj_delete

! ------------------------------------------------------------------------------

type :: mtraj
  integer :: nnn
end type mtraj

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine traj_create(self)
use variables_mod
implicit none
type(mtraj), intent(inout) :: self
self%nnn = 1
write(0,*)'mtraj_mod:traj_create not implemented'
end subroutine traj_create

! ------------------------------------------------------------------------------

subroutine traj_delete(self)
implicit none
type(mtraj), intent(inout) :: self
self%nnn = 0
write(0,*)'mtraj_mod:traj_delete not implemented'
end subroutine traj_delete

! ------------------------------------------------------------------------------

end module mtraj_mod
