
! ------------------------------------------------------------------------------

SUBROUTINE ODB_SETUP_C(C_SELF, C_GEOM, c_len, c_conf) BIND(C,NAME='odb_setup_f90')

use iso_c_binding
use parkind1, only : jpim
USE GEOMETRY_MOD
USE OBS_SPACE_MOD
use config_mod, only : config_get_string

IMPLICIT NONE
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(C_PTR), INTENT(INOUT) :: C_GEOM
integer(kind=c_int), intent(in) :: c_len  !< Window length in seconds
type(c_ptr), intent(in)    :: c_conf  !< configuration

TYPE(OBS_SPACE), POINTER :: SELF
TYPE(GEOMETRY), POINTER :: GEOM
integer(kind=jpim) :: ilen
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: clnamelist

ALLOCATE(SELF)
CALL C_F_POINTER(C_GEOM,GEOM)
ilen = c_len
clnamelist = config_get_string(c_conf, len(clnamelist), "naml_obs_setup");
CALL SELF%SETUP(GEOM, ilen,trim(clnamelist))
C_SELF = c_loc(SELF)

END SUBROUTINE ODB_SETUP_C

! ------------------------------------------------------------------------------

SUBROUTINE ODB_DELETE_C(C_SELF) BIND(C,NAME='odb_delete_f90')
USE ISO_C_BINDING
use odb_module
USE OBS_SPACE_MOD

IMPLICIT NONE
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(OBS_SPACE), POINTER :: SELF

CALL C_F_POINTER(C_SELF,SELF)

write(0,*)'obs_delete: closing ODB'
CALL CLOSEDB(.TRUE.)
write(0,*)'obs_delete: ODB closed'

END SUBROUTINE ODB_DELETE_C

! ------------------------------------------------------------------------------

SUBROUTINE OBS_GENERATE_C(C_SELF,C_CONF,C_T1,C_T2) BIND(C,NAME='obs_generate_f90')
USE ISO_C_BINDING
IMPLICIT NONE
TYPE(C_PTR), INTENT(INOUT) :: C_SELF
TYPE(C_PTR), INTENT(IN) :: C_CONF
TYPE(C_PTR), INTENT(IN) :: C_T1
TYPE(C_PTR), INTENT(IN) :: C_T2

!TYPE(ZZZZZZZ), POINTER :: SELF
!CALL C_F_POINTER(C_SELF,SELF)

call abor1_ftn("OBS_GENERATE not implemented")

END SUBROUTINE OBS_GENERATE_C

! ------------------------------------------------------------------------------
