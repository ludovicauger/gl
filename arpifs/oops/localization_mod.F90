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

!> Handle localization matrix for the IFS

module localization_mod
use parkind1, only : jpim, jprb
implicit none
private

public :: localization, create_localization, delete_localization, localize

! ------------------------------------------------------------------------------

type :: localization
  integer(kind=jpim) :: nnn
end type localization

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!subroutine create_localization(self, geom, c_config)
subroutine create_localization(self, geom)
!use iso_c_binding
use geometry_mod, only : geometry
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
type(localization), intent(inout) :: self
type(geometry),    intent(in)    :: geom
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!type(c_ptr),        intent(in)    :: c_config

IF (LHOOK) CALL DR_HOOK('localization_mod:create_localization',0,ZHOOK_HANDLE)

self%nnn = 1
write(0,*)'localization_mod:create_localization not implemented'

IF (LHOOK) CALL DR_HOOK('localization_mod:create_localization',1,ZHOOK_HANDLE)

end subroutine create_localization

! ------------------------------------------------------------------------------

subroutine delete_localization(self)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
type(localization), intent(inout) :: self
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('localization_mod:delete_localization',0,ZHOOK_HANDLE)

self%nnn = 0
write(0,*)'localization_mod:delete_localization not implemented'

IF (LHOOK) CALL DR_HOOK('localization_mod:delete_localization',1,ZHOOK_HANDLE)

end subroutine delete_localization

! ------------------------------------------------------------------------------

subroutine localize(self, dx)
use fields_mod, only : fields
implicit none
type(localization), intent(in)    :: self
type(fields),      intent(inout) :: dx
write(0,*)'localization_mod:localize not implemented'
end subroutine localize

! ------------------------------------------------------------------------------

end module localization_mod
