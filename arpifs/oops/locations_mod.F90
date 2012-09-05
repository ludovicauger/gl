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

!> Handle locations for the IFS model

module locations_mod

use parkind1, only : jpim

implicit none
private

public :: locations, locations_delete, locations_nobs

! ------------------------------------------------------------------------------

type :: locations
  integer :: nnn
end type locations

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine locations_delete(self)
implicit none
type(locations), intent(inout) :: self
self%nnn = 0
end subroutine locations_delete

! ------------------------------------------------------------------------------

subroutine locations_nobs(self, kobs)
implicit none
type(locations), intent(in) :: self
integer(kind=jpim), intent(out) :: kobs
kobs=1
end subroutine locations_nobs

! ------------------------------------------------------------------------------

end module locations_mod
