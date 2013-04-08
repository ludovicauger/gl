MODULE YOMGMV

! Module containing t,t-dt,t+dt gridpoint arrays (apart from GFL) for dynamics
! and all "pointers" for accesssing elements in the arrays
! GMV and GMVS are permanently allocated, GMVT1 and GMVT1S temporary

!-------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE TYPE_GMVS, ONLY : TYPE_T0,TYPE_T9,TYPE_T1,TYPE_PH9

IMPLICIT NONE
SAVE

!-------------------------------------------------------------------------

REAL(KIND=JPRB),POINTER :: GMV   (:,:,:,:) => NULL() ! Multilevel fields at t and t-dt
REAL(KIND=JPRB),POINTER :: GMVS  (:,:,:)   => NULL() ! Single level fields at t snd t-dt
REAL(KIND=JPRB),POINTER :: GMVT1 (:,:,:,:) => NULL() ! Multilevel fields at t+dt
REAL(KIND=JPRB),POINTER :: GMVT1S(:,:,:)   => NULL() ! Single level fields at t+dt 
REAL(KIND=JPRB),POINTER :: GMV5  (:,:,:,:) => NULL() ! Multilevel fields trajectory
REAL(KIND=JPRB),POINTER :: GMV5S (:,:,:)   => NULL() ! Single level fields trajectory 
! The following two fields are for 3-D FGAT (LIDMODEL)
REAL(KIND=JPRB),POINTER :: GMV_DEPART  (:,:,:,:) => NULL() ! Multilevel fields departure
REAL(KIND=JPRB),POINTER :: GMVS_DEPART (:,:,:)   => NULL() ! Single level fields departure

INTEGER(KIND=JPIM) :: NDIMGMV ! Third dim. of GMV "(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)"
INTEGER(KIND=JPIM) :: NDIMGMVS ! Second dim. GMVS "(NPROMA,NDIMGMVS,NGPBLKS)"

!-------------------------------------------------------------------------

TYPE(TYPE_T0)  :: YT0  ! Pointers to time t quantities
TYPE(TYPE_T9)  :: YT9  ! Pointers to time t-dt quantities
TYPE(TYPE_T1)  :: YT1  ! Pointers to time t+dt quantities
TYPE(TYPE_PH9) :: YPH9 ! Pointers to physics time t-dt quantities
TYPE(TYPE_T0)  :: YT5  ! Pointers to trajectory quantities

!-------------------------------------------------------------------------

! Pointers (offsets) for individual fields in GMV grid-point arrays

INTEGER(KIND=JPIM) :: MGPGMV_U   ! U-wind
INTEGER(KIND=JPIM) :: MGPGMV_V   ! V-wind
INTEGER(KIND=JPIM) :: MGPGMV_T   ! Temperature
INTEGER(KIND=JPIM) :: MGPGMV_SPD ! Pressure departure variable
INTEGER(KIND=JPIM) :: MGPGMV_SVD ! Vertical div or velocity variable
INTEGER(KIND=JPIM) :: MGPGMV_NHX ! NHX term
INTEGER(KIND=JPIM) :: NGPGMV     ! Number og grid-point GMV fields

!$OMP THREADPRIVATE(MGPGMV_U,MGPGMV_V,MGPGMV_T,MGPGMV_SPD,MGPGMV_SVD,MGPGMV_NHX,NGPGMV)

!-------------------------------------------------------------------------

TYPE :: TYPE_YOMGMV
PRIVATE
REAL(KIND=JPRB),POINTER :: GMV   (:,:,:,:)       => NULL()
REAL(KIND=JPRB),POINTER :: GMVS  (:,:,:)         => NULL()
REAL(KIND=JPRB),POINTER :: GMVT1 (:,:,:,:)       => NULL()
REAL(KIND=JPRB),POINTER :: GMVT1S(:,:,:)         => NULL()
REAL(KIND=JPRB),POINTER :: GMV5  (:,:,:,:)       => NULL()
REAL(KIND=JPRB),POINTER :: GMV5S (:,:,:)         => NULL()
REAL(KIND=JPRB),POINTER :: GMV_DEPART  (:,:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: GMVS_DEPART (:,:,:)   => NULL()

INTEGER(KIND=JPIM) :: NDIMGMV
INTEGER(KIND=JPIM) :: NDIMGMVS

TYPE(TYPE_T0)  :: YT0
TYPE(TYPE_T9)  :: YT9
TYPE(TYPE_T1)  :: YT1
TYPE(TYPE_PH9) :: YPH9
TYPE(TYPE_T0)  :: YT5

INTEGER(KIND=JPIM) :: MGPGMV_U
INTEGER(KIND=JPIM) :: MGPGMV_V
INTEGER(KIND=JPIM) :: MGPGMV_T
INTEGER(KIND=JPIM) :: MGPGMV_SPD
INTEGER(KIND=JPIM) :: MGPGMV_SVD
INTEGER(KIND=JPIM) :: MGPGMV_NHX
INTEGER(KIND=JPIM) :: NGPGMV
END TYPE TYPE_YOMGMV

!-------------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMGMV(T)
  
  IMPLICIT NONE
  TYPE(TYPE_YOMGMV), INTENT(IN) :: T

  GMV         => T%GMV
  GMVS        => T%GMVS
  GMVT1       => T%GMVT1
  GMVT1S      => T%GMVT1S
  GMV5        => T%GMV5
  GMV5S       => T%GMV5S
  GMV_DEPART  => T%GMV_DEPART
  GMVS_DEPART => T%GMVS_DEPART

  NDIMGMV  = T%NDIMGMV
  NDIMGMVS = T%NDIMGMVS

  YT0  = T%YT0
  YT9  = T%YT9
  YT1  = T%YT1
  YPH9 = T%YPH9
  YT5  = T%YT5

  MGPGMV_U   = T%MGPGMV_U
  MGPGMV_V   = T%MGPGMV_V
  MGPGMV_T   = T%MGPGMV_T
  MGPGMV_SPD = T%MGPGMV_SPD
  MGPGMV_SVD = T%MGPGMV_SVD
  MGPGMV_NHX = T%MGPGMV_NHX
  NGPGMV     = T%NGPGMV

END SUBROUTINE SET_YOMGMV

SUBROUTINE SAVE_YOMGMV(T)
  
  IMPLICIT NONE
  TYPE(TYPE_YOMGMV), INTENT(OUT) :: T

  T%GMV         => GMV
  T%GMVS        => GMVS
  T%GMVT1       => GMVT1
  T%GMVT1S      => GMVT1S
  T%GMV5        => GMV5
  T%GMV5S       => GMV5S
  T%GMV_DEPART  => GMV_DEPART
  T%GMVS_DEPART => GMVS_DEPART

  T%NDIMGMV  = NDIMGMV
  T%NDIMGMVS = NDIMGMVS

  T%YT0  = YT0
  T%YT9  = YT9
  T%YT1  = YT1
  T%YPH9 = YPH9
  T%YT5  = YT5

  T%MGPGMV_U   = MGPGMV_U
  T%MGPGMV_V   = MGPGMV_V
  T%MGPGMV_T   = MGPGMV_T
  T%MGPGMV_SPD = MGPGMV_SPD
  T%MGPGMV_SVD = MGPGMV_SVD
  T%MGPGMV_NHX = MGPGMV_NHX
  T%NGPGMV     = NGPGMV

END SUBROUTINE SAVE_YOMGMV

END MODULE YOMGMV

