
!> Interfaces to be called from C++ for Fortran handling of
!> observation operator trajectories.

! ------------------------------------------------------------------------------

SUBROUTINE OBS_EQUIV_TL_C(C_SELF,C_ODB,C_GOM,C_OVEC,C_BIAS,C_GOM5) BIND(C,NAME='allobs_equiv_tl_f90')

USE ISO_C_BINDING
USE ALLOBS_OPER_MOD
USE OBSVEC_MOD
USE VARBC_CLASS, ONLY : CLASS_VARBC
use yomlun   , only : nulout
use supergom_class
use gom_list_mod, only : gom_list

IMPLICIT NONE

TYPE(C_PTR), INTENT(IN) :: C_SELF
TYPE(C_PTR), INTENT(IN) :: C_ODB
integer(kind=c_int), intent(in) :: c_gom
TYPE(C_PTR), INTENT(INOUT) :: C_OVEC
TYPE(C_PTR), INTENT(IN) :: C_BIAS
integer(kind=c_int), intent(in) :: c_gom5

TYPE(ALLOBS_OPER), POINTER :: SELF
TYPE(TYPE_OBSVEC), POINTER :: OVEC
class(class_supergom), POINTER :: YGOM
class(class_supergom), POINTER :: YGOM5
TYPE(CLASS_VARBC), POINTER :: BIAS

CALL C_F_POINTER(C_SELF,SELF)
!CALL C_F_POINTER(C_ODB,ODB)
call gom_list%get(c_gom, ygom)
CALL C_F_POINTER(C_OVEC,OVEC)
CALL C_F_POINTER(C_BIAS,BIAS)
call gom_list%get(c_gom5, ygom5)

write(nulout,*)'OBS_EQUIV_TL gom in'
call ygom%print_rms()
write(nulout,*)'OBS_EQUIV_TL gom5'
call ygom5%print_rms()

CALL OBS_EQUIV_TL(SELF,OVEC,BIAS,YGOM,YGOM5)

CALL PRINTINFO(OVEC, 'OBS_EQUIV_TL out')

END SUBROUTINE OBS_EQUIV_TL_C

! ------------------------------------------------------------------------------

SUBROUTINE OBS_EQUIV_AD_C(C_SELF,C_ODB,C_GOM,C_OVEC,C_BIAS,C_GOM5) BIND(C,NAME='allobs_equiv_ad_f90')

USE ISO_C_BINDING
USE ALLOBS_OPER_MOD
USE OBSVEC_MOD
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE YOMMP0   , ONLY : MYPROC
use yomlun   , only : nulout
use supergom_class
use gom_list_mod, only : gom_list

IMPLICIT NONE

TYPE(C_PTR), INTENT(IN) :: C_SELF
TYPE(C_PTR), INTENT(IN) :: C_ODB
integer(kind=c_int), intent(in) :: c_gom
TYPE(C_PTR), INTENT(IN) :: C_OVEC
TYPE(C_PTR), INTENT(INOUT) :: C_BIAS
integer(kind=c_int), intent(in) :: c_gom5

TYPE(ALLOBS_OPER), POINTER :: SELF
TYPE(TYPE_OBSVEC), POINTER :: OVEC
class(class_supergom), POINTER :: YGOM
class(class_supergom), POINTER :: YGOM5
TYPE(CLASS_VARBC), POINTER :: BIAS

CALL C_F_POINTER(C_SELF,SELF)
!CALL C_F_POINTER(C_ODB,ODB)
call gom_list%get(c_gom, ygom)
CALL C_F_POINTER(C_OVEC,OVEC)
CALL C_F_POINTER(C_BIAS,BIAS)
call gom_list%get(c_gom5, ygom5)

write(nulout,*)'OBS_EQUIV_AD gom 5'
call ygom5%print_rms()

CALL PRINTINFO(OVEC, 'OBS_EQUIV_AD in')

CALL OBS_EQUIV_AD(SELF,OVEC,BIAS,YGOM,YGOM5)

write(nulout,*)'OBS_EQUIV_AD gom out'
call ygom%print_rms()

END SUBROUTINE OBS_EQUIV_AD_C

! ------------------------------------------------------------------------------
