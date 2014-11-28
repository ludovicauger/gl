MODULE YOMWFPDS

! Internal control of horizontal interpolations

! LQUAD   : .TRUE. if any quadratic interpolation
! LWSTD04 : .TRUE. if any bilinear interpolation (*) without any mask
! LWLAN04 : .TRUE. if any bilinear interpolation (*) with land mask
! LWSEA04 : .TRUE. if any bilinear interpolation (*) with sea mask
! LWSTD12 : .TRUE. if any quadratic interpolation without any mask
! LWLAN12 : .TRUE. if any quadratic interpolation with land mask
! LWSEA12 : .TRUE. if any quadratic interpolation with sea mask 
! LWIC    : .TRUE. if isolated lakes/islands array is allocated and computed
! LWSFX04 : .TRUE. if PREP fields are to be interpolated
! LPSLSFX/NPSLSFX indices for validity mask selection

!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE


LOGICAL :: LQUAD
LOGICAL :: LWSTD04
LOGICAL :: LWLAN04
LOGICAL :: LWSEA04
LOGICAL :: LWSTD12
LOGICAL :: LWLAN12
LOGICAL :: LWSEA12
LOGICAL :: LWSFX04
LOGICAL :: LWIC

LOGICAL :: LPSLSFX (4, 16)
INTEGER (KIND=JPIM) :: NPSLSFX (0:1,0:1,0:1,0:1)

!-----------------------------------------------------------------------------

END MODULE YOMWFPDS
