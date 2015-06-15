MODULE YOMGMV5

USE PARKIND1  , ONLY : JPRB
USE TYPE_GMVS , ONLY : TYPE_T0

IMPLICIT NONE
SAVE

!-------------------------------------------------------------------------
! Module containing trajectory gridpoint arrays (apart from GFL) for dynamics
! and all "pointers" for accesssing elements in the arrays
!-------------------------------------------------------------------------

TYPE :: TGMV5

REAL(KIND=JPRB), ALLOCATABLE :: GMV5  (:,:,:,:)       ! Multilevel fields trajectory
REAL(KIND=JPRB), ALLOCATABLE :: GMV5S (:,:,:)         ! Single level fields trajectory 
! The following two fields are for 3-D FGAT (LIDMODEL)
REAL(KIND=JPRB), ALLOCATABLE :: GMV_DEPART  (:,:,:,:) ! Multilevel fields departure
REAL(KIND=JPRB), ALLOCATABLE :: GMVS_DEPART (:,:,:)   ! Single level fields departure


TYPE(TYPE_T0)  :: YT5  ! Pointers to trajectory quantities

END TYPE TGMV5

!!TYPE(TGMV5), POINTER :: YRGMV5 => NULL() !! now obsolete

END MODULE YOMGMV5

