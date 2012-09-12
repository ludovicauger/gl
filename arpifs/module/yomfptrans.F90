MODULE YOMFPTRANS

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! NFPRESOL  : resolution indicator of the output spectral transforms
! NMDLRESOL : resolution indicator of the model

! NFPSPEC2  : sum of all the local spectral dimensions of the output domains 
! NMDLSPEC2 : local spectral dimension of the input model
! NFPSPOFF  : offset from one local spectrum to another

! NMDLPROC  : Number of MPI tasks (attributed by the model)

INTEGER(KIND=JPIM) :: NMDLPROC
INTEGER(KIND=JPIM) :: NFPSPEC2
INTEGER(KIND=JPIM) :: NMDLSPEC2
INTEGER(KIND=JPIM) :: NMDLRESOL
INTEGER(KIND=JPIM), ALLOCATABLE  :: NFPRESOL(:)
INTEGER(KIND=JPIM), ALLOCATABLE  :: NFPSPOFF(:)

END MODULE YOMFPTRANS
