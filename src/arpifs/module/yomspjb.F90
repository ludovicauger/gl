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

! -   Splitting of the array SPA3JB & SPA2JB (used in balance operators)

REAL(KIND=JPRB),POINTER:: SPVORJB(:,:)
REAL(KIND=JPRB),POINTER:: SPDIVJB(:,:)
REAL(KIND=JPRB),POINTER:: SPTJB(:,:)
REAL(KIND=JPRB),POINTER:: SPQJB(:,:)
REAL(KIND=JPRB),POINTER:: SPO3JB(:,:)
REAL(KIND=JPRB),POINTER:: SPSPJB(:)

!  === Non-hydrostatic variables ===
REAL(KIND=JPRB),POINTER:: SPSPDJB(:,:)
REAL(KIND=JPRB),POINTER:: SPSVDJB(:,:)
!     ------------------------------------------------------------------

! -   Background fields


REAL(KIND=JPRB),ALLOCATABLE,TARGET:: SP7A3(:,:,:)  ! 3D spectral variables.
REAL(KIND=JPRB),ALLOCATABLE,TARGET:: SP7A2(:,:)    ! 2D spectral variables.
REAL(KIND=JPRB),ALLOCATABLE,TARGET:: SP7A1(:,:)    ! mean values of (U,V).
REAL(KIND=JPRB),ALLOCATABLE,TARGET :: GP7A3(:,:,:,:) ! 3D gridpoint variables

!     ------------------------------------------------------------------

! -   Splitting of the background variables

REAL(KIND=JPRB),POINTER:: SP7VOR(:,:)              ! Vorticity.
REAL(KIND=JPRB),POINTER:: SP7DIV(:,:)              ! Divergence.
REAL(KIND=JPRB),POINTER:: SP7HV(:,:,:)             ! GMV thermodynamic var.
REAL(KIND=JPRB),POINTER:: SP7T(:,:)                ! Temperature.
REAL(KIND=JPRB),POINTER:: SP7SPD(:,:)              ! Pressure departure var.
REAL(KIND=JPRB),POINTER:: SP7SVD(:,:)              ! Vertical divergence var.
REAL(KIND=JPRB),POINTER:: SP7Q(:,:)                ! Specific humidity.
REAL(KIND=JPRB),POINTER:: SP7O3(:,:)               ! Ozone.
REAL(KIND=JPRB),POINTER:: SP7W(:,:)                ! Liquid water.
REAL(KIND=JPRB),POINTER:: SP7S(:,:)                ! Ice.
REAL(KIND=JPRB),POINTER:: SP7D2D(:,:)              ! 2D variables.
REAL(KIND=JPRB),POINTER:: SP7SP(:)                 ! Log of surface pressure.
REAL(KIND=JPRB),POINTER:: SP7VELT1(:)              ! etadot dprehyd/deta.
REAL(KIND=JPRB),POINTER:: SP7UB(:)                 ! mean value of U.
REAL(KIND=JPRB),POINTER:: SP7VB(:)                 ! mean value of V.

! -   Splitting of the array SPA1

! === 1D vertical profiles of zonal and meridional mean wind components, resp.
REAL(KIND=JPRB),POINTER:: SPUBJB(:)
REAL(KIND=JPRB),POINTER:: SPVBJB(:)

!     ------------------------------------------------------------------
END MODULE YOMSPJB
