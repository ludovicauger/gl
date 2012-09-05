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

public :: model, model_create, model_delete

! ------------------------------------------------------------------------------

type :: model
  integer :: nnn
end type model

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine model_create(self, vars, tlvars)
use variables_mod
implicit none
type(model), intent(inout) :: self
type(variables), intent(inout) :: vars
type(variables), intent(inout) :: tlvars
self%nnn = 1
call variables_create(vars)
call variables_create(tlvars)
end subroutine model_create

! ------------------------------------------------------------------------------

subroutine model_delete(self)
implicit none
type(model), intent(inout) :: self
self%nnn = 0
end subroutine model_delete

! ------------------------------------------------------------------------------

end module model_mod
