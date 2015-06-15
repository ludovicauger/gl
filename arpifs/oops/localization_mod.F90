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

MODULE LOCALIZATION_MOD
USE PARKIND1, ONLY : JPIM, JPRB
IMPLICIT NONE
PRIVATE

PUBLIC :: LOCALIZATION, CREATE_LOCALIZATION, DELETE_LOCALIZATION, LOCALIZE

! ------------------------------------------------------------------------------

TYPE :: LOCALIZATION
  INTEGER(KIND=JPIM) :: NNN
END TYPE LOCALIZATION

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

!subroutine create_localization(self, geom, c_config)
SUBROUTINE CREATE_LOCALIZATION(SELF, GEOM)
!use iso_c_binding
USE GEOMETRY_MOD, ONLY : GEOMETRY
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE
TYPE(LOCALIZATION), INTENT(INOUT) :: SELF
TYPE(GEOMETRY),    INTENT(IN)    :: GEOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!type(c_ptr),        intent(in)    :: c_config

IF (LHOOK) CALL DR_HOOK('localization_mod:create_localization',0,ZHOOK_HANDLE)

SELF%NNN = 1
WRITE(0,*)'localization_mod:create_localization not implemented'

IF (LHOOK) CALL DR_HOOK('localization_mod:create_localization',1,ZHOOK_HANDLE)

END SUBROUTINE CREATE_LOCALIZATION

! ------------------------------------------------------------------------------

SUBROUTINE DELETE_LOCALIZATION(SELF)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE
TYPE(LOCALIZATION), INTENT(INOUT) :: SELF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('localization_mod:delete_localization',0,ZHOOK_HANDLE)

SELF%NNN = 0
WRITE(0,*)'localization_mod:delete_localization not implemented'

IF (LHOOK) CALL DR_HOOK('localization_mod:delete_localization',1,ZHOOK_HANDLE)

END SUBROUTINE DELETE_LOCALIZATION

! ------------------------------------------------------------------------------

SUBROUTINE LOCALIZE(SELF, DX)
USE FIELDS_MOD, ONLY : FIELDS
IMPLICIT NONE
TYPE(LOCALIZATION), INTENT(IN)    :: SELF
TYPE(FIELDS),      INTENT(INOUT) :: DX
WRITE(0,*)'localization_mod:localize not implemented'
END SUBROUTINE LOCALIZE

! ------------------------------------------------------------------------------

END MODULE LOCALIZATION_MOD
