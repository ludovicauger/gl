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

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_create_c(c_self, c_linear) BIND(C,NAME='ifs_gom_create_f90')
USE iso_c_binding
use gom_mod
use config_mod
use ostats_mod, only : ostats

implicit none
type(c_ptr), intent(inout) :: c_self
integer(c_int), intent(in) :: c_linear

type(type_gom), pointer :: self
logical :: lltl

lltl = (c_linear == 1)

call ostats(51,0,CC='ifs_gom_create_c')
allocate(self)
CALL SUGOMS(SELF, lltl)
c_self=c_loc(self)
call ostats(51,1)

END SUBROUTINE ifs_gom_create_c

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_delete_c(C_SELF) BIND(C,NAME='ifs_gom_delete_f90')
USE ISO_C_BINDING
use GOM_MOD
use ostats_mod, only : ostats

IMPLICIT NONE
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(TYPE_GOM), POINTER :: SELF

call ostats(52,0,CC='ifs_gom_delete_c')
CALL C_F_POINTER(C_SELF,SELF)
write(0,*)'CALLING GOM_DESTROY'
CALL GOM_DESTROY(SELF)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN ifs_gom_interface.F90'
!DEALLOCATE(SELF)
call ostats(52,1)

END SUBROUTINE ifs_gom_delete_c

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_zero_c(C_SELF) BIND(C,NAME='ifs_gom_zero_f90')
USE ISO_C_BINDING
USE GOM_MOD 
USE PARKIND1
use ostats_mod, only : ostats

IMPLICIT NONE
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(TYPE_GOM), POINTER :: SELF

call ostats(53,0,CC='ifs_gom_zero_c')
CALL C_F_POINTER(C_SELF,SELF)
CALL GOM_SET_ALL(SELF,0.0_JPRB)
call ostats(53,1)

END SUBROUTINE ifs_gom_zero_c

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_dotprod_c(C_SELF,C_OTHER, C_ZZ) BIND(C,NAME='ifs_gom_dotprod_f90')
USE ISO_C_BINDING
USE GOM_MOD 
USE PARKIND1
use ostats_mod, only : ostats

IMPLICIT NONE
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(C_PTR), INTENT(INOUT) :: C_OTHER
REAL(C_DOUBLE), INTENT(OUT) :: C_ZZ
TYPE(TYPE_GOM), POINTER :: SELF, OTHER
REAL(KIND=JPRB) :: ZZ

CALL C_F_POINTER(C_SELF,SELF)
CALL C_F_POINTER(C_OTHER,OTHER)
call ostats(55,0,CC='ifs_gom_dotprod_c')
CALL GOM_DOTPROD(SELF,OTHER,ZZ)
call ostats(55,1)
C_ZZ=ZZ

END SUBROUTINE ifs_gom_dotprod_c

! ------------------------------------------------------------------------------
