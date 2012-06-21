MODULE YOMSPJB

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral Jb arrays

! -   STATE VARIABLES OF THE MODEL

REAL(KIND=JPRB),ALLOCATABLE,TARGET :: SPA3JB(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE,TARGET :: SPA2JB(:,:)
! -   MEAN VALUES OF THE WIND COMPONENTS (LAM)
REAL(KIND=JPRB),ALLOCATABLE,TARGET :: SPA1JB(:,:)

!     ------------------------------------------------------------------

! -   Splitting of the array SPA3,SP5A3,SP7A3

!  === Momentum variables ===
REAL(KIND=JPRB),POINTER:: SPVORJB(:,:)
REAL(KIND=JPRB),POINTER:: SPDIVJB(:,:)

!  === Thermodynamical variables ===
REAL(KIND=JPRB),POINTER:: SPTJB(:,:)

!  === Non-hydrostatic variables ===
REAL(KIND=JPRB),POINTER:: SPSPDJB(:,:)
REAL(KIND=JPRB),POINTER:: SPSVDJB(:,:)

REAL(KIND=JPRB),POINTER:: SPGFLJB(:,:,:)
REAL(KIND=JPRB),POINTER:: SPQJB(:,:)
REAL(KIND=JPRB),POINTER:: SPO3JB(:,:)

! -   Splitting of the array SPA2

! === 2D dyn. fields and surface pressure ===
REAL(KIND=JPRB),POINTER:: SPSPJB(:)

! -   Splitting of the array SPA1

! === 1D vertical profiles of zonal and meridional mean wind components, resp.
REAL(KIND=JPRB),POINTER:: SPUBJB(:)
REAL(KIND=JPRB),POINTER:: SPVBJB(:)

!     ------------------------------------------------------------------
END MODULE YOMSPJB
