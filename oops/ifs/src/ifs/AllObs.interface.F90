
! ------------------------------------------------------------------------------

SUBROUTINE OBS_OPER_SETUP_C(C_ODB, C_SELF) BIND(C,NAME='obs_oper_setup_f90')

USE ISO_C_BINDING
USE ALLOBS_OPER_MOD
USE OBS_SPACE_MOD

IMPLICIT NONE
TYPE(C_PTR), INTENT(IN)    :: C_ODB
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(ALLOBS_OPER), POINTER :: SELF
TYPE(OBS_SPACE), POINTER :: ODB

CALL C_F_POINTER(C_ODB,ODB)
ALLOCATE(SELF)
CALL OBS_OPER_SETUP(SELF, odb)
C_SELF = c_loc(SELF)

END SUBROUTINE OBS_OPER_SETUP_C

! ------------------------------------------------------------------------------

SUBROUTINE OBS_OPER_DELETE_C(C_SELF) BIND(C,NAME='obs_oper_delete_f90')
USE ISO_C_BINDING
USE ALLOBS_OPER_MOD
IMPLICIT NONE
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(ALLOBS_OPER), POINTER :: SELF

CALL C_F_POINTER(C_SELF,SELF)
CALL OBS_OPER_DELETE(SELF)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN obs_oper_delete'
!DEALLOCATE(SELF)

END SUBROUTINE OBS_OPER_DELETE_C

! ------------------------------------------------------------------------------

SUBROUTINE OBS_EQUIV_C(C_SELF,C_ODB,C_GOM,C_OVEC,C_BIAS) BIND(C,NAME='allobs_equiv_f90')

USE ISO_C_BINDING
USE ALLOBS_OPER_MOD
USE OBSVEC_MOD
USE VARBC_CLASS, ONLY : CLASS_VARBC
use gom_list_mod, only : gom_list
use supergom_class
use yomlun   , only : nulout

IMPLICIT NONE

TYPE(C_PTR), INTENT(IN) :: C_SELF
TYPE(C_PTR), INTENT(IN) :: C_ODB
integer(kind=c_int), intent(in) :: c_gom
TYPE(C_PTR), INTENT(INOUT) :: C_OVEC
TYPE(C_PTR), INTENT(IN) :: C_BIAS

TYPE(ALLOBS_OPER), POINTER :: SELF
class(class_supergom), POINTER :: YGOM
TYPE(TYPE_OBSVEC), POINTER :: OVEC
TYPE(CLASS_VARBC), POINTER :: BIAS

CALL C_F_POINTER(C_SELF,SELF)
!CALL C_F_POINTER(C_ODB,ODB)
call gom_list%get(c_gom, ygom)
CALL C_F_POINTER(C_OVEC,OVEC)
CALL C_F_POINTER(C_BIAS,BIAS)

write(nulout,*)'OBS_EQUIV gom in'
call ygom%print_rms()

CALL OBS_EQUIV(SELF,OVEC,BIAS,YGOM)

CALL PRINTINFO(OVEC, 'OBS_EQUIV out')

END SUBROUTINE OBS_EQUIV_C

! ------------------------------------------------------------------------------

SUBROUTINE OBS_SETERROR_C(C_ODB,C_SELF,C_CONF) BIND(C,NAME='allobs_seterror_f90')
USE ISO_C_BINDING
IMPLICIT NONE
TYPE(C_PTR), INTENT(IN) :: C_ODB
TYPE(C_PTR), INTENT(IN) :: C_SELF
TYPE(C_PTR), INTENT(IN) :: C_CONF
call abor1_ftn("OBS_SETERROR_C not implemented")
END SUBROUTINE OBS_SETERROR_C

! ------------------------------------------------------------------------------
