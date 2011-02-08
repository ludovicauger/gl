MODULE YOMGMV_PTRS

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

! Pointers (offsets) for individual fields in GMV grid-point arrays
! (may be merged with YOMGMV later).

INTEGER(KIND=JPIM) :: MGPGMV_U   ! U-wind
INTEGER(KIND=JPIM) :: MGPGMV_V   ! V-wind
INTEGER(KIND=JPIM) :: MGPGMV_T   ! Temperature
INTEGER(KIND=JPIM) :: MGPGMV_SPD ! Pressure departure variable
INTEGER(KIND=JPIM) :: MGPGMV_SVD ! Vertical div or velocity variable
INTEGER(KIND=JPIM) :: MGPGMV_NHX ! NHX term
INTEGER(KIND=JPIM) :: NGPGMV     ! Number og grid-point GMV fields

END MODULE YOMGMV_PTRS
