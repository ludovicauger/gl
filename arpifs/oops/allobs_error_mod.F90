module allobs_error_mod

use obsvec_mod

implicit none
private

public :: allobs_error, r_create, r_delete, r_linearize, &
        & r_mult, r_invmult, r_mean, r_randomize

! ------------------------------------------------------------------------------

type :: allobs_error
  type(type_obsvec) :: sigma
  type(type_obsvec) :: rdiag
  type(type_obsvec) :: rinvd  ! Could allocate only if used
end type allobs_error

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine r_create(self)
use obsvec_mod
use parkind1, only : jprb
use yomhook,  only : lhook, dr_hook

implicit none
type(allobs_error), intent(inout) :: self
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_create',0,ZHOOK_HANDLE)

call read_obsvec(self%sigma, 'obserro')
call clone(self%sigma, self%rdiag)
call mul(self%rdiag, self%sigma)
call clone(self%rdiag, self%rinvd)
call invert(self%rinvd)
  
IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_create',1,ZHOOK_HANDLE)
end subroutine r_create

! ------------------------------------------------------------------------------

subroutine r_delete(self)
use parkind1, only : jprb
use yomhook,  only : lhook, dr_hook

implicit none
type(allobs_error), intent(inout) :: self
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_delete',0,ZHOOK_HANDLE)

call delete(self%sigma)
call delete(self%rdiag)
call delete(self%rinvd)

IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_delete',1,ZHOOK_HANDLE)
end subroutine r_delete

! ------------------------------------------------------------------------------

subroutine r_linearize(self, yobs)
use obsvec_mod
use parkind1, only : jprb
use yomhook,  only : lhook, dr_hook

implicit none
type(allobs_error), intent(inout) :: self
type(type_obsvec), intent(in) :: yobs
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_linearize',0,ZHOOK_HANDLE)
! Nothing yet...
IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_linearize',1,ZHOOK_HANDLE)
end subroutine r_linearize

! ------------------------------------------------------------------------------

subroutine r_mult(self, dy1, dy2)
use obsvec_mod
use parkind1, only : jprb
use yomhook,  only : lhook, dr_hook

implicit none
type(allobs_error), intent(in) :: self
type(type_obsvec), intent(in)    :: dy1
type(type_obsvec), intent(inout) :: dy2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_mult',0,ZHOOK_HANDLE)
dy2 = dy1
call mul(dy2, self%rdiag)
IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_mult',1,ZHOOK_HANDLE)
end subroutine r_mult

! ------------------------------------------------------------------------------

subroutine r_invmult(self, dy1, dy2)
use obsvec_mod
use parkind1, only : jprb
use yomhook,  only : lhook, dr_hook

implicit none
type(allobs_error), intent(in) :: self
type(type_obsvec), intent(in)    :: dy1
type(type_obsvec), intent(inout) :: dy2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_invmult',0,ZHOOK_HANDLE)
dy2 = dy1
call mul(dy2, self%rinvd)
IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_invmult',1,ZHOOK_HANDLE)
end subroutine r_invmult

! ------------------------------------------------------------------------------

function r_mean(self)
use parkind1, only : jprb
use yomhook,  only : lhook, dr_hook
implicit none
type(allobs_error), intent(in) :: self
real(kind=jprb) :: zmin, zmax, zavg
real(kind=jprb) :: r_mean
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_mean',0,ZHOOK_HANDLE)
call minmaxavg(self%sigma, zmin, zmax, zavg)
r_mean = zavg
IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_mean',1,ZHOOK_HANDLE)
end function r_mean

! ------------------------------------------------------------------------------

subroutine r_randomize(self, yy)
use obsvec_mod
use parkind1, only : jprb
use yomhook,  only : lhook, dr_hook

implicit none
type(allobs_error), intent(in) :: self
type(type_obsvec), intent(inout) :: yy
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_randomize',0,ZHOOK_HANDLE)
call random(yy)
call mul(yy, self%sigma)
IF (LHOOK) CALL DR_HOOK('allobs_error_mod:r_randomize',1,ZHOOK_HANDLE)
end subroutine r_randomize

! ------------------------------------------------------------------------------

end module allobs_error_mod
