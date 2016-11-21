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

!> Handle variables for the IFS model

MODULE VARIABLES_MOD

IMPLICIT NONE
PRIVATE

PUBLIC :: VARIABLES, VARIABLES_CREATE, VARIABLES_DELETE, VARIABLES_CLONE, &
        & HAS_SURFACE, HAS_FULLGFL, IS_LINEAR

! ------------------------------------------------------------------------------

TYPE :: VARIABLES
  PRIVATE
  LOGICAL :: LINIT  = .false.
  LOGICAL :: LINEAR = .false.
  LOGICAL :: LCTRLV = .false.
END TYPE VARIABLES

! ------------------------------------------------------------------------------

#include "abor1.intfb.h"

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE VARIABLES_CREATE(SELF, LDLIN, LDCTL)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(INOUT) :: SELF
LOGICAL, INTENT(IN) :: LDLIN, LDCTL
SELF%LINEAR = LDLIN
SELF%LCTRLV = LDCTL
SELF%LINIT = .true.
END SUBROUTINE VARIABLES_CREATE

! ------------------------------------------------------------------------------

SUBROUTINE VARIABLES_CLONE(SELF, OTHER)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(INOUT) :: SELF
TYPE(VARIABLES), INTENT(IN) :: OTHER
IF (.not.other%linit) call abor1('VARIABLES_CLONE: input not initialized')
SELF%LINIT  = OTHER%LINIT
SELF%LINEAR = OTHER%LINEAR
SELF%LCTRLV = OTHER%LCTRLV
END SUBROUTINE VARIABLES_CLONE

! ------------------------------------------------------------------------------

SUBROUTINE VARIABLES_DELETE(SELF)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(INOUT) :: SELF
SELF%LINIT  = .false.
SELF%LINEAR = .false.
SELF%LCTRLV = .false.
END SUBROUTINE VARIABLES_DELETE

! ------------------------------------------------------------------------------

FUNCTION HAS_SURFACE(SELF)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(IN) :: SELF
LOGICAL :: HAS_SURFACE
IF (.not.self%linit) call abor1('VARIABLES:HAS_SURFACE: input not initialized')
HAS_SURFACE = .NOT.SELF%LINEAR .AND. .NOT.SELF%LCTRLV
END FUNCTION HAS_SURFACE

! ------------------------------------------------------------------------------

FUNCTION HAS_FULLGFL(SELF)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(IN) :: SELF
LOGICAL :: HAS_FULLGFL
IF (.not.self%linit) call abor1('VARIABLES:HAS_FULLGFL: input not initialized')
HAS_FULLGFL = .NOT.SELF%LINEAR .AND. .NOT.SELF%LCTRLV
END FUNCTION HAS_FULLGFL

! ------------------------------------------------------------------------------

FUNCTION IS_LINEAR(SELF)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(IN) :: SELF
LOGICAL :: IS_LINEAR
IF (.not.self%linit) call abor1('VARIABLES:IS_LINEAR: input not initialized')
IS_LINEAR = SELF%LINEAR
END FUNCTION IS_LINEAR

! ------------------------------------------------------------------------------

END MODULE VARIABLES_MOD
