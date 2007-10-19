MODULE YOM_GRID_BICONSERV
USE PARKIND1 , ONLY : JPIM     ,JPRB
IMPLICIT NONE
SAVE

! ----------------------------------------------------------------------------

! Pressure fields for interpolation "high resolution towards low resolution"
! conservation.
! * RHRDELP     : grid-point high resolution pressure depths
! * RLRDELP     : grid-point low resolution pressure depths
! * SPSP_G_B    : spectral logarithm of surface pressure

REAL(KIND=JPRB),ALLOCATABLE :: RHRDELP (:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RLRDELP (:,:)
REAL(KIND=JPRB),ALLOCATABLE :: SPSP_G_B (:)

! ----------------------------------------------------------------------------

END MODULE YOM_GRID_BICONSERV
