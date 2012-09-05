MODULE YOMFPTRANS

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! JPMAX_RESOL : maximum number of resolutions
! LETRANS  : kind of transform (LAM or Global), for each resolution.
!            .TRUE. if the current resolution is LAM, .FALSE. if Global
! NFPRESOL : resolution indicator of the output spectral transforms
! NMDLRESOL : resolution indicator of the model

INTEGER(KIND=JPIM), PARAMETER :: JPMAX_RESOL=50
LOGICAL            :: LETRANS(JPMAX_RESOL)=.FALSE.
INTEGER(KIND=JPIM) :: NMDLRESOL
INTEGER(KIND=JPIM), ALLOCATABLE  :: NFPRESOL(:)

END MODULE YOMFPTRANS
