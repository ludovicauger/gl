MODULE YOMCVA

USE PARKIND1  ,ONLY : JPIM

USE CONTROL_VECTORS

IMPLICIT NONE
SAVE

!     ------------------------------------------------------------------
!      YOMCVA

! NVA3SP        : Number of 3D fields in the control vector which
!                 are spectral fields in the model (ie in SPA3).
! NVA3GP        : Number of 3D fields in the control vector which
!                 are grid point fields in the model (ie in GPUABUF).
! NVA3D         : Total number of 3D fields in the control vector
!                 (ie NVA3D=NVA3SP+NVA3GP).
! NVA2D         : Total number of 2D fields in the control vector.
! NVATOV        : DIMENSION OF TOVS CONTOL VARIABLE (part of NVADIM)
! NVATOVV       : NUMBER OF TOVS CONTOL VARIABLES 
! NVAPARAM      : Number of scalar parameters in control variable
! NGRBVAR       : Grib codes of fields in control variable
! NVA1D         : Dimension of LAM Aladin mean wind components in ctl vec

INTEGER(KIND=JPIM) :: NVA3SP
INTEGER(KIND=JPIM) :: NVA3GP
INTEGER(KIND=JPIM) :: NVA3D
INTEGER(KIND=JPIM) :: NVA2D
INTEGER(KIND=JPIM) :: NVA1D
INTEGER(KIND=JPIM) :: NVATOV
INTEGER(KIND=JPIM) :: NVATOVV
INTEGER(KIND=JPIM) :: NVAPARAM

#ifdef RS6K
TYPE(control_vector), SAVE :: YVAZX  ! SAVE is already the default for the
TYPE(control_vector), SAVE :: YVAZG  ! module but the IBM compiler complains.
TYPE(control_vector), SAVE :: YSCALP
TYPE(control_vector), SAVE :: YRSCALP
TYPE(control_vector), SAVE :: YSCALPSQRT
TYPE(control_vector), SAVE :: YRSCALPSQRT
#else
TYPE(control_vector) :: YVAZX
TYPE(control_vector) :: YVAZG
TYPE(control_vector) :: YSCALP
TYPE(control_vector) :: YRSCALP
TYPE(control_vector) :: YSCALPSQRT
TYPE(control_vector) :: YRSCALPSQRT
#endif

INTEGER(KIND=JPIM), ALLOCATABLE :: NGRBVAR(:)

!     ------------------------------------------------------------------
END MODULE YOMCVA
