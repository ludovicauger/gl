MODULE YOMSPBD

USE PARKIND1  ,ONLY : JPRB, JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays
!     SP(X) for (X)

! -   STATE VARIABLES OF THE MODEL

REAL(KIND=JPRB),POINTER :: SPA3BD(:,:,:)  => NULL() ! 3D variables.
REAL(KIND=JPRB),POINTER :: SPA2BD(:,:)    => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER :: SPA1BD(:,:)    => NULL() ! mean values of (U,V)
REAL(KIND=JPRB),ALLOCATABLE,TARGET :: SPA3CPL(:,:,:,:)  ! 3D variables.
REAL(KIND=JPRB),ALLOCATABLE,TARGET :: SPA2CPL(:,:,:)    ! 2D variables.
REAL(KIND=JPRB),ALLOCATABLE,TARGET :: SPA1CPL(:,:,:) ! mean values of (U,V)

!     ------------------------------------------------------------------

! -   Splitting of the array SPA3BD

!  === Momentum variables ===
REAL(KIND=JPRB),POINTER:: SPVORBD(:,:)               ! Vorticity.
REAL(KIND=JPRB),POINTER:: SPDIVBD(:,:)               ! Divergence.

!  === GMV Thermodynamical variables ===
REAL(KIND=JPRB),POINTER:: SPHVBD(:,:,:)              ! GMV thermodynamic var.
REAL(KIND=JPRB),POINTER:: SPTBD(:,:)                 ! Temperature.
REAL(KIND=JPRB),POINTER:: SPSPDBD(:,:)               ! Pressure departure var.
REAL(KIND=JPRB),POINTER:: SPSVDBD(:,:)               ! Vertical divergence var.
REAL(KIND=JPRB),POINTER:: SPNHXBD(:,:)               ! "X" part of total div.

!  === GFL variables ===
REAL(KIND=JPRB),POINTER:: SPGFLBD(:,:,:)             ! GFL variables.
REAL(KIND=JPRB),POINTER:: SPQBD(:,:)                 ! Specific humidity.
REAL(KIND=JPRB),POINTER:: SPO3BD(:,:)                ! Ozone.
REAL(KIND=JPRB),POINTER:: SPLBD(:,:)                 ! Liquid water.
REAL(KIND=JPRB),POINTER:: SPIBD(:,:)                 ! Ice.

! -   Splitting of the array SPA2BD

! === 2D dyn. fields and surface pressure ===
REAL(KIND=JPRB),POINTER:: SPD2DBD(:,:)               ! 2D variables.
REAL(KIND=JPRB),POINTER:: SPSPBD(:)                  ! Log of surface pressure.

! -   Splitting of the array SPA1BD

REAL(KIND=JPRB),POINTER:: SPUBBD(:)                  ! mean value of U.
REAL(KIND=JPRB),POINTER:: SPVBBD(:)                  ! mean value of V.

! === Boundary conditions ===
REAL(KIND=JPRB),POINTER:: SPC2DBD(:,:)               ! boundary data.
REAL(KIND=JPRB),POINTER:: SPORBD(:)                  ! surface orography.

! === Switches for application of spectral boundary conditions ===
LOGICAL :: LSPBDC=.FALSE.     ! Boundary conditions applied in spectral space
LOGICAL :: LPREPSPBDC ! Preparation of spectral boundary conditions
INTEGER(KIND=JPIM) :: IRECUR=0
!     ------------------------------------------------------------------
END MODULE YOMSPBD
