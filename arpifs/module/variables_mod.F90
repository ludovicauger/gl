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

!> Handle variables for the IFS model

module variables_mod

use parkind1, only : jpim
implicit none
private

public :: variables, variables_create, variables_delete, variables_clone

! ------------------------------------------------------------------------------

type :: variables
  integer(kind=jpim) :: nnn
end type variables

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine variables_create(self)
implicit none
type(variables), intent(inout) :: self
self%nnn = 1
end subroutine variables_create

! ------------------------------------------------------------------------------

subroutine variables_clone(self, other)
implicit none
type(variables), intent(in)    :: self
type(variables), intent(inout) :: other
other%nnn = self%nnn
end subroutine variables_clone

! ------------------------------------------------------------------------------

subroutine variables_delete(self)
implicit none
type(variables), intent(inout) :: self
self%nnn = 0
end subroutine variables_delete

! ------------------------------------------------------------------------------

end module variables_mod
