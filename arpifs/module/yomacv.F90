MODULE YOMACV

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE

!*
!      /YOMACV/ - ALPHA CONTROL VARIABLE RELEVANT PARAMETERS

!     SEBASTIEN MASSART     *ECMWF*

!     --------- definition of ACV through namelist NAMACV --------------------

!     LJB_ACV:    .T. => Jb uses alpha control variable.
!     NACV:       number of ensemble
!     RACVS:      Coeficient for the static part (1. => no ensemble)
!     MGRBACV:    Grib code of the alpha control variable.

LOGICAL                         :: LJB_ACV
INTEGER(KIND=JPIM)              :: NACV
REAL(KIND=JPRB)                 :: RACVS
INTEGER(KIND=JPIM), ALLOCATABLE :: MGRBACV(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MHYBRIDVAR(:)
!
END MODULE YOMACV
