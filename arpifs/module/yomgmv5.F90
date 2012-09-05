MODULE YOMGMV5

! Module containing trajectory gridpoint arrays (apart from GFL) for dynamics
! and all "pointers" for accesssing elements in the arrays

!-------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE TYPE_GMVS, ONLY : TYPE_T0

IMPLICIT NONE
SAVE

!-------------------------------------------------------------------------

REAL(KIND=JPRB),POINTER :: GMV5  (:,:,:,:) => NULL() ! Multilevel fields trajectory
REAL(KIND=JPRB),POINTER :: GMV5S (:,:,:)   => NULL() ! Single level fields trajectory 
! The following two fields are for 3-D FGAT (LIDMODEL)
REAL(KIND=JPRB),POINTER :: GMV_DEPART  (:,:,:,:) => NULL() ! Multilevel fields departure
REAL(KIND=JPRB),POINTER :: GMVS_DEPART (:,:,:)   => NULL() ! Single level fields departure

!-------------------------------------------------------------------------

TYPE(TYPE_T0)  :: YT5  ! Pointers to trajectory quantities

!-------------------------------------------------------------------------

TYPE :: TYPE_YOMGMV5
PRIVATE
REAL(KIND=JPRB),POINTER :: GMV5  (:,:,:,:)       => NULL()
REAL(KIND=JPRB),POINTER :: GMV5S (:,:,:)         => NULL()
REAL(KIND=JPRB),POINTER :: GMV_DEPART  (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GMVS_DEPART (:,:,:)   => NULL()

TYPE(TYPE_T0)  :: YT5
END TYPE TYPE_YOMGMV5

!-------------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMGMV5(T)
  
  IMPLICIT NONE
  TYPE(TYPE_YOMGMV5), INTENT(IN) :: T

  GMV5        => T%GMV5
  GMV5S       => T%GMV5S
  GMV_DEPART  => T%GMV_DEPART
  GMVS_DEPART => T%GMVS_DEPART

  YT5  = T%YT5

END SUBROUTINE SET_YOMGMV5

SUBROUTINE SAVE_YOMGMV5(T)
  
  IMPLICIT NONE
  TYPE(TYPE_YOMGMV5), INTENT(OUT) :: T

  T%GMV5        => GMV5
  T%GMV5S       => GMV5S
  T%GMV_DEPART  => GMV_DEPART
  T%GMVS_DEPART => GMVS_DEPART

  T%YT5  = YT5

END SUBROUTINE SAVE_YOMGMV5

END MODULE YOMGMV5

