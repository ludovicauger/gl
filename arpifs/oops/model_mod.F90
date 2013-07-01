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

module model_mod

implicit none
private

public :: model, model_create, model_delete, &
        & model_init, model_step, model_step_traj, &
        & model_inittl, model_steptl, model_stepad, model_initad

! ------------------------------------------------------------------------------

type :: model
  integer :: nnn
end type model

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine model_create(self, geom, pt)
use geometry_mod
use parkind1, only: jprb
implicit none
type(model), intent(inout) :: self
type(geometry), intent(in) :: geom
real(kind=jprb), intent(in) :: pt

self%nnn = 1
end subroutine model_create

! ------------------------------------------------------------------------------

subroutine model_delete(self)
implicit none
type(model), intent(inout) :: self
self%nnn = 0
end subroutine model_delete

! ------------------------------------------------------------------------------
subroutine model_init(self, xx)
use fields_mod, only : fields
implicit none
type(model), intent(in) :: self
type(fields), intent(inout) :: xx
end subroutine model_init
! ------------------------------------------------------------------------------
subroutine model_step(self, xx)
use fields_mod, only : fields
implicit none
type(model), intent(in) :: self
type(fields), intent(inout) :: xx
end subroutine model_step
! ------------------------------------------------------------------------------
subroutine model_step_traj(self, xx, traj)
use fields_mod, only : fields
use mtraj_mod, only : mtraj
implicit none
type(model), intent(in) :: self
type(fields), intent(inout) :: xx
type(mtraj), intent(inout) :: traj
end subroutine model_step_traj
! ------------------------------------------------------------------------------
subroutine model_inittl(self, dx, traj)
use fields_mod, only : fields
use mtraj_mod, only : mtraj
implicit none
type(model), intent(in) :: self
type(fields), intent(inout) :: dx
type(mtraj), intent(in) :: traj
end subroutine model_inittl
! ------------------------------------------------------------------------------
subroutine model_steptl(self, dx, traj)
use fields_mod, only : fields
use mtraj_mod, only : mtraj
implicit none
type(model), intent(in) :: self
type(fields), intent(inout) :: dx
type(mtraj), intent(in) :: traj
end subroutine model_steptl
! ------------------------------------------------------------------------------
subroutine model_initad(self, dx, traj)
use fields_mod, only : fields
use mtraj_mod, only : mtraj
implicit none
type(model), intent(in) :: self
type(fields), intent(inout) :: dx
type(mtraj), intent(in) :: traj
end subroutine model_initad
! ------------------------------------------------------------------------------
subroutine model_stepad(self, dx, traj)
use fields_mod, only : fields
use mtraj_mod, only : mtraj
implicit none
type(model), intent(in) :: self
type(fields), intent(inout) :: dx
type(mtraj), intent(in) :: traj
end subroutine model_stepad
! ------------------------------------------------------------------------------

end module model_mod
