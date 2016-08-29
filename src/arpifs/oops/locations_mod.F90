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

!> Handle locations for the IFS model

MODULE LOCATIONS_MOD

USE PARKIND1, ONLY : JPIM
USE YOMLOCS,  ONLY : TLOCS

IMPLICIT NONE
PRIVATE

PUBLIC :: LOCATIONS, LOCATIONS_DELETE, LOCATIONS_NOBS

! ------------------------------------------------------------------------------

TYPE :: LOCATIONS
INTEGER(KIND=JPIM), ALLOCATABLE :: NSTAPROFS(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NTSLTPROF(:)
TYPE(TLOCS),        ALLOCATABLE :: YLOCS(:) 
END TYPE LOCATIONS

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE LOCATIONS_DELETE(SELF)
IMPLICIT NONE
TYPE(LOCATIONS), INTENT(INOUT) :: SELF
END SUBROUTINE LOCATIONS_DELETE

! ------------------------------------------------------------------------------

SUBROUTINE LOCATIONS_NOBS(SELF, KOBS)
IMPLICIT NONE
TYPE(LOCATIONS), INTENT(IN) :: SELF
INTEGER(KIND=JPIM), INTENT(OUT) :: KOBS

IF (ALLOCATED(SELF%YLOCS)) THEN
  KOBS = SIZE(SELF%YLOCS)
ELSE
  KOBS = 0
ENDIF

END SUBROUTINE LOCATIONS_NOBS

! ------------------------------------------------------------------------------

END MODULE LOCATIONS_MOD
