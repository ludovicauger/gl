module locations_mod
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


use parkind1, only : jpim
use yomectab, only : tecvar
use yomlun,   only : nulout

implicit none
private

! ------------------------------------------------------------------------------

type, public :: locations
  type(tecvar) :: obslocs

contains

  procedure :: create
  procedure :: delete
  procedure :: nobs

end type locations

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine create(self, odb, tbgn, tend)
use obs_space_mod
use datetime_tmp_mod
implicit none
class(locations), intent(inout) :: self
type(obs_space), intent(in) :: odb
integer(kind=jpim), intent(in) :: tbgn, tend

integer(kind=jpim) :: islot, ibgn, iend, ihalf, tnow, jslot

#include "abor1.intfb.h"

ibgn = -1
iend = -1

write(nulout,*)'locations:create: window length = ',odb%nwinlen
write(nulout,*)'locations:create: number slots = ',odb%nactim
write(nulout,*)'locations:create: current slot = ',tbgn,tend

if (odb%nactim > 1) then
  islot = odb%nwinlen / (odb%nactim-1)
  ihalf = islot / 2
else
  islot = odb%nwinlen
  ihalf = islot
endif

tnow = 0
jslot = 0
if (tbgn == 0) ibgn = 0

do jslot = 1, odb%nactim
  if (jslot == 1 .or. jslot == odb%nactim) then
    tnow = tnow + ihalf
  else
    tnow = tnow + islot
  endif
  if (tbgn == tnow) ibgn = jslot
  if (tend == tnow) iend = jslot
enddo

self%obslocs%ntslotnos = ibgn + 1
self%obslocs%ntslotnoe = iend

write(nulout,*)'locations:create: islot, ibgn, iend = ', islot, ibgn, iend
write(nulout,*)'locations:create: ntslotno s, e = ', self%obslocs%ntslotnos, self%obslocs%ntslotnoe

if (ibgn < 0 .or. ibgn >= odb%nactim) call abor1('Error slot begin')
if (iend <= 0 .or. iend > odb%nactim) call abor1('Error slot end')
if (iend < ibgn) call abor1('Error time slots')

end subroutine create

! ------------------------------------------------------------------------------

subroutine delete(self)
implicit none
class(locations), intent(inout) :: self
end subroutine delete

! ------------------------------------------------------------------------------

! Not actually used for now
integer(kind=jpim) function nobs(self)
implicit none
class(locations), intent(in) :: self
nobs = 0
end function nobs

! ------------------------------------------------------------------------------

end module locations_mod
