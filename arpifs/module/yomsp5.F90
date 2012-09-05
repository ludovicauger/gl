MODULE YOMSP5

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays
!     SP5(X) for trajectory of (X),

! -   TRAJECTORY

REAL(KIND=JPRB),POINTER:: SP5A3(:,:,:)    => NULL() ! 3D variables.
REAL(KIND=JPRB),POINTER:: SP5A2(:,:)      => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER:: SP5A1(:,:)      => NULL() ! mean values of (U,V).

!     ------------------------------------------------------------------

! -   Splitting of the array SP5A3

!  === Momentum variables ===
REAL(KIND=JPRB),POINTER:: SP5VOR(:,:)     => NULL() ! Vorticity.
REAL(KIND=JPRB),POINTER:: SP5DIV(:,:)     => NULL() ! Divergence.

!  === GMV Thermodynamical variables ===
REAL(KIND=JPRB),POINTER:: SP5HV(:,:,:)    => NULL() ! GMV thermodynamic var.
REAL(KIND=JPRB),POINTER:: SP5T(:,:)       => NULL() ! Temperature.
REAL(KIND=JPRB),POINTER:: SP5SPD(:,:)     => NULL() ! Pressure departure var.
REAL(KIND=JPRB),POINTER:: SP5SVD(:,:)     => NULL() ! Vertical divergence var.

!  === GFL variables ===
REAL(KIND=JPRB),POINTER:: SP5GFL(:,:,:)   => NULL() ! GFL variables.
REAL(KIND=JPRB),POINTER:: SP5Q(:,:)       => NULL() ! Specific humidity.
REAL(KIND=JPRB),POINTER:: SP5O3(:,:)      => NULL() ! Ozone.
REAL(KIND=JPRB),POINTER:: SP5L(:,:)       => NULL() ! Liquid water.
REAL(KIND=JPRB),POINTER:: SP5I(:,:)       => NULL() ! Ice.

! -   Splitting of the array SP5A2

! === 2D dyn. fields and surface pressure ===
REAL(KIND=JPRB),POINTER:: SP5D2D(:,:)     => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER:: SP5SP(:)        => NULL() ! Log of surface pressure.

! === etadot dprehyd/deta (used in ALADIN) ===
REAL(KIND=JPRB),POINTER:: SP5VELT1(:)     => NULL() ! etadot dprehyd/deta.

! -   Splitting of the array SP5A1

REAL(KIND=JPRB),POINTER:: SP5UB(:)        => NULL() ! mean value of U.
REAL(KIND=JPRB),POINTER:: SP5VB(:)        => NULL() ! mean value of V.

!     ------------------------------------------------------------------

TYPE :: TYPE_YOMSP5
PRIVATE
REAL(KIND=JPRB),POINTER :: SP5A3(:,:,:)    => NULL()
REAL(KIND=JPRB),POINTER :: SP5A2(:,:)      => NULL()
REAL(KIND=JPRB),POINTER :: SP5A1(:,:)      => NULL()

REAL(KIND=JPRB),POINTER:: SP5VOR(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5DIV(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SPNHX(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SP5HV(:,:,:)     => NULL()
REAL(KIND=JPRB),POINTER:: SP5T(:,:)        => NULL()
REAL(KIND=JPRB),POINTER:: SP5SPD(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5SVD(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5GFL(:,:,:)    => NULL()
REAL(KIND=JPRB),POINTER:: SP5Q(:,:)        => NULL()
REAL(KIND=JPRB),POINTER:: SP5O3(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SP5L(:,:)        => NULL()
REAL(KIND=JPRB),POINTER:: SP5I(:,:)        => NULL()

REAL(KIND=JPRB),POINTER:: SP5D2D(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5SP(:)         => NULL()
REAL(KIND=JPRB),POINTER:: SP5VELT1(:)      => NULL()

REAL(KIND=JPRB),POINTER:: SP5UB(:)         => NULL()
REAL(KIND=JPRB),POINTER:: SP5VB(:)         => NULL()
END TYPE TYPE_YOMSP5

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMSP5(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMSP5), INTENT(IN) :: T

  SP5A3    => T%SP5A3
  SP5A2    => T%SP5A2
  SP5A1    => T%SP5A1

  SP5VOR   => T%SP5VOR
  SP5DIV   => T%SP5DIV
  SP5HV    => T%SP5HV
  SP5T     => T%SP5T
  SP5SPD   => T%SP5SPD
  SP5SVD   => T%SP5SVD
  SP5GFL   => T%SP5GFL
  SP5Q     => T%SP5Q
  SP5O3    => T%SP5O3
  SP5L     => T%SP5L
  SP5I     => T%SP5I

  SP5D2D   => T%SP5D2D
  SP5SP    => T%SP5SP
  SP5VELT1 => T%SP5VELT1

  SP5UB    => T%SP5UB
  SP5VB    => T%SP5VB

END SUBROUTINE SET_YOMSP5


SUBROUTINE SAVE_YOMSP5(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMSP5), INTENT(OUT) :: T

  T%SP5A3    => SP5A3
  T%SP5A2    => SP5A2
  T%SP5A1    => SP5A1

  T%SP5VOR   => SP5VOR
  T%SP5DIV   => SP5DIV
  T%SP5HV    => SP5HV
  T%SP5T     => SP5T
  T%SP5SPD   => SP5SPD
  T%SP5SVD   => SP5SVD
  T%SP5GFL   => SP5GFL
  T%SP5Q     => SP5Q
  T%SP5O3    => SP5O3
  T%SP5L     => SP5L
  T%SP5I     => SP5I

  T%SP5D2D   => SP5D2D
  T%SP5SP    => SP5SP
  T%SP5VELT1 => SP5VELT1

  T%SP5UB    => SP5UB
  T%SP5VB    => SP5VB

END SUBROUTINE SAVE_YOMSP5

END MODULE YOMSP5
