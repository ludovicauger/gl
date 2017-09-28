MODULE FULLPOS

USE YOMFPCNT     , ONLY : TFPCNT
USE YOMFPGEOMETRY, ONLY : TFPGEOMETRY
USE YOMVERT      , ONLY : TVAB
USE YOMFPFILTERS , ONLY : TFPFILTERS
USE EINT_MOD     , ONLY : SL_STRUCT
USE YOMWFPB      , ONLY : TFPWSTD
USE YOMFPOP      , ONLY : TFPIOH


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! FULLPOS DATA OBJECT

TYPE TFPOS

! Controler
TYPE(TFPCNT) :: YFPCNT

! Horizontal geometry
TYPE(TFPGEOMETRY) :: YFPGEOMETRY

! Vertical geometry
TYPE (TVAB) :: YFPVAB

! Spectral filters
TYPE(TFPFILTERS)  :: YFPFILTERS

! Horizontal halos management
TYPE(SL_STRUCT) :: YFPSTRUCT

! Interpolator
TYPE(TFPWSTD) :: YFPWSTD

! I/O handling
TYPE(TFPIOH) :: YFPIOH

END TYPE TFPOS

!     ------------------------------------------------------------------      
END MODULE FULLPOS
