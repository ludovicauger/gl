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

USE PARKIND1, ONLY : JPIM
IMPLICIT NONE
PRIVATE

PUBLIC :: VARIABLES, VARIABLES_CREATE, VARIABLES_DELETE, VARIABLES_CLONE

! ------------------------------------------------------------------------------

TYPE :: VARIABLES
  LOGICAL :: LINCREMENT = .FALSE.
END TYPE VARIABLES

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE VARIABLES_CREATE(SELF,LDINCREMENT)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(INOUT) :: SELF
LOGICAL, OPTIONAL :: LDINCREMENT
IF (PRESENT(LDINCREMENT)) SELF%LINCREMENT = LDINCREMENT
END SUBROUTINE VARIABLES_CREATE

! ------------------------------------------------------------------------------

SUBROUTINE VARIABLES_CLONE(SELF, OTHER)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(IN)    :: SELF
TYPE(VARIABLES), INTENT(INOUT) :: OTHER
OTHER%LINCREMENT = SELF%LINCREMENT
END SUBROUTINE VARIABLES_CLONE

! ------------------------------------------------------------------------------

SUBROUTINE VARIABLES_DELETE(SELF)
IMPLICIT NONE
TYPE(VARIABLES), INTENT(INOUT) :: SELF
END SUBROUTINE VARIABLES_DELETE

! ------------------------------------------------------------------------------

END MODULE VARIABLES_MOD
