MODULE YOMDIMF

USE PARKIND1 , ONLY : JPIM

IMPLICIT NONE

SAVE

! === NUMBER OF FIELDS ========================================================

! NFTHER : number of spectral thermodynamic variables
! NF3D   = number of 3D fields in the state of the model
! NFD2D  : number of 2D fields in the dynamics
! NFC2D  : number of 2D fields in the boundaries
! NPPM   : Number of interpolation methods in post-processing
! NS3D   : number of 3D fields in spectral space
! NS2D   : number of 2D fields in spectral space
! NS1D   : number of 1D fields in spectral space (for Aladin consistency -CF)

INTEGER(KIND=JPIM) :: NFTHER
INTEGER(KIND=JPIM) :: NF3D
INTEGER(KIND=JPIM) :: NFD2D
INTEGER(KIND=JPIM) :: NFC2D
INTEGER(KIND=JPIM) :: NPPM
INTEGER(KIND=JPIM) :: NS3D
INTEGER(KIND=JPIM) :: NS2D
INTEGER(KIND=JPIM) :: NS1D

! === GRID POINT ARRAYS =======================================================

! LVOR  : controls the allocation of vorticity
! LADER : controls the allocation of vor div and derivatives
! LUVDER: controls the allocation of derivatives for u and v
! LSPT  : .TRUE. if temperature variable as spectral field

LOGICAL :: LVOR
LOGICAL :: LADER
LOGICAL :: LUVDER
LOGICAL :: LSPT

! === OTHER QUANTITIES ========================================================

! NUNDEFLD: index value for unused/undefined fields (default=-9999)
!         : should be set to 1 when using compiler subscript checking
! NTOTFNUDG : number of fields when grid point nudging

INTEGER(KIND=JPIM) :: NUNDEFLD
INTEGER(KIND=JPIM) :: NTOTFNUDG

!     ------------------------------------------------------------------
END MODULE YOMDIMF
