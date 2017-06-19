module gom_list_mod

use supergom_class

#define LISTED_TYPE class_supergom

!> Linked list interface - defines registry_t type
#include "linkedList.intf.F90"

!> Global registry
type(registry_t) :: gom_list

private
public gom_list

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!> Linked list implementation
#include "linkedList.F90"

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_create_c(c_self, c_odb, c_var, c_geom, c_model) BIND(C,NAME='ifs_gom_create_f90')
USE iso_c_binding
use supergom_class
use config_mod
use geometry_mod
use type_model, only : model
use obs_space_mod
use vars_list_mod, only : vars_list
USE YOMDIMO, ONLY : NACTIM
USE YOMLOCS, ONLY : TOBSLOCS,OBSLOCS_CREATE,OBSLOCS_DESTROY
use variables_mod
use model_list_mod

implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_odb
integer(kind=c_int), intent(in) :: c_var
type(c_ptr), intent(in)    :: c_geom
integer(kind=c_int), intent(in)    :: c_model

class(class_supergom), pointer :: self
type(OBS_SPACE)      , pointer :: odb
class(variables)     , pointer :: var
type(geometry)       , pointer :: geom
class(model)         , pointer :: model_obj
TYPE(TOBSLOCS)                 :: YOBSLOCS
logical :: lll

call gom_list%add(c_self)
call gom_list%get(c_self, self)

call c_f_pointer(c_odb, odb)
call vars_list%get(c_var, var)
call c_f_pointer(c_geom, geom)
call models_list%get(c_model, model_obj)

lll = is_linear(var)

CALL OBSLOCS_CREATE(YOBSLOCS, geom, NACTIM, odb%NOBPROF, odb%NOBPROFG, odb%NOBTOT)
call self%create(geom, model_obj, yobslocs, lll)
CALL OBSLOCS_DESTROY(YOBSLOCS)

END SUBROUTINE ifs_gom_create_c

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_delete_c(c_self) BIND(C,NAME='ifs_gom_delete_f90')
USE ISO_C_BINDING
use supergom_class

IMPLICIT NONE
integer(kind=c_int), intent(inout) :: c_self
class(class_supergom), pointer :: SELF

call gom_list%get(c_self, self)
CALL self%supergom_destroy()
call gom_list%remove(c_self)

END SUBROUTINE ifs_gom_delete_c

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_zero_c(C_SELF) BIND(C,NAME='ifs_gom_zero_f90')
USE ISO_C_BINDING
use supergom_class
USE PARKIND1

IMPLICIT NONE
integer(kind=c_int), intent(in) :: c_self
class(class_supergom), POINTER :: SELF

call gom_list%get(c_self, self)
!CALL SELF%ZERO

END SUBROUTINE ifs_gom_zero_c

! ------------------------------------------------------------------------------

SUBROUTINE ifs_gom_dotprod_c(C_SELF,C_OTHER, C_ZZ) BIND(C,NAME='ifs_gom_dotprod_f90')
USE ISO_C_BINDING
use supergom_class
USE PARKIND1

IMPLICIT NONE
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_other
REAL(C_DOUBLE), INTENT(OUT) :: C_ZZ
class(class_supergom), POINTER :: SELF, OTHER
REAL(KIND=JPRB) :: ZZ

call gom_list%get(c_self, self)
call gom_list%get(c_other, other)
!CALL SUPERGOM_DOTPROD(SELF,OTHER,ZZ)
zz=0.0
C_ZZ=ZZ

END SUBROUTINE ifs_gom_dotprod_c

! ------------------------------------------------------------------------------

end module gom_list_mod
