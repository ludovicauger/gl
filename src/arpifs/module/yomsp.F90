MODULE YOMSP

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays
!     SP(X) for (X), SP5(X) for trajectory of (X),

! -   STATE VARIABLES OF THE MODEL

REAL(KIND=JPRB),POINTER :: SPA3(:,:,:)    => NULL() ! 3D variables.
REAL(KIND=JPRB),POINTER :: SPA2(:,:)      => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER :: SPAUX(:,:,:)   => NULL() ! auxiliary variables.
! -   MEAN VALUES OF THE WIND COMPONENTS (LAM)
REAL(KIND=JPRB),POINTER :: SPA1(:,:)      => NULL() ! mean values of (U,V).

! -   TRAJECTORY

REAL(KIND=JPRB),POINTER:: SP5A3(:,:,:)    => NULL() ! 3D variables.
REAL(KIND=JPRB),POINTER:: SP5A2(:,:)      => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER:: SP5A1(:,:)      => NULL() ! mean values of (U,V).

! -   "EXTRA SPECTRAL ARRAYS FOR SAVING PURPOSES"

REAL(KIND=JPRB),POINTER:: SPA3SAVE(:,:,:) => NULL() ! 3D variables.
REAL(KIND=JPRB),POINTER:: SPA2SAVE(:,:)   => NULL() ! 2D variables.

REAL(KIND=JPRB),POINTER:: SPSPSAVE(:)     => NULL() ! SPSP variable.
REAL(KIND=JPRB),POINTER:: SPA3INI(:,:,:)  => NULL() ! 3D variables.
REAL(KIND=JPRB),POINTER:: SPA2INI(:,:)    => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER:: SPA1INI(:,:)    => NULL() ! mean values of (U,V).
!     ------------------------------------------------------------------

! -   Splitting of the array SPA3,SP5A3

!  === Momentum variables ===
REAL(KIND=JPRB),POINTER:: SPVOR(:,:)      => NULL() ! Vorticity.
REAL(KIND=JPRB),POINTER:: SPDIV(:,:)      => NULL() ! Divergence.

REAL(KIND=JPRB),POINTER:: SP5VOR(:,:)     => NULL() ! Vorticity.
REAL(KIND=JPRB),POINTER:: SP5DIV(:,:)     => NULL() ! Divergence.

!  === GMV Thermodynamical variables ===
REAL(KIND=JPRB),POINTER:: SPHV(:,:,:)     => NULL() ! GMV thermodynamic var.
REAL(KIND=JPRB),POINTER:: SPT(:,:)        => NULL() ! Temperature.
REAL(KIND=JPRB),POINTER:: SPSPD(:,:)      => NULL() ! Pressure departure var.
REAL(KIND=JPRB),POINTER:: SPSVD(:,:)      => NULL() ! Vertical divergence var.
REAL(KIND=JPRB),POINTER:: SPNHX(:,:)      => NULL() ! "X" part of total div.

REAL(KIND=JPRB),POINTER:: SP5HV(:,:,:)    => NULL() ! GMV thermodynamic var.
REAL(KIND=JPRB),POINTER:: SP5T(:,:)       => NULL() ! Temperature.
REAL(KIND=JPRB),POINTER:: SP5SPD(:,:)     => NULL() ! Pressure departure var.
REAL(KIND=JPRB),POINTER:: SP5SVD(:,:)     => NULL() ! Vertical divergence var.

!  === GFL variables ===
REAL(KIND=JPRB),POINTER:: SPGFL(:,:,:)    => NULL() ! GFL variables.
REAL(KIND=JPRB),POINTER:: SPQ(:,:)        => NULL() ! Specific humidity.
REAL(KIND=JPRB),POINTER:: SPO3(:,:)       => NULL() ! Ozone.
REAL(KIND=JPRB),POINTER:: SPL(:,:)        => NULL() ! Liquid water.
REAL(KIND=JPRB),POINTER:: SPI(:,:)        => NULL() ! Ice.

REAL(KIND=JPRB),POINTER:: SP5GFL(:,:,:)   => NULL() ! GFL variables.
REAL(KIND=JPRB),POINTER:: SP5Q(:,:)       => NULL() ! Specific humidity.
REAL(KIND=JPRB),POINTER:: SP5O3(:,:)      => NULL() ! Ozone.
REAL(KIND=JPRB),POINTER:: SP5L(:,:)       => NULL() ! Liquid water.
REAL(KIND=JPRB),POINTER:: SP5I(:,:)       => NULL() ! Ice.

! -   Splitting of the array SPA2

! === 2D dyn. fields and surface pressure ===
REAL(KIND=JPRB),POINTER:: SPD2D(:,:)      => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER:: SPSP(:)         => NULL() ! Log of surface pressure.

REAL(KIND=JPRB),POINTER:: SP5D2D(:,:)     => NULL() ! 2D variables.
REAL(KIND=JPRB),POINTER:: SP5SP(:)        => NULL() ! Log of surface pressure.

! === etadot dprehyd/deta (used in ALADIN) ===
REAL(KIND=JPRB),POINTER:: SPEVELT1(:)     => NULL() ! etadot dprehyd/deta.
REAL(KIND=JPRB),POINTER:: SP5VELT1(:)     => NULL() ! etadot dprehyd/deta.

! === Boundary conditions ===
REAL(KIND=JPRB),POINTER:: SPC2D(:,:)      => NULL() ! boundary data.
REAL(KIND=JPRB),POINTER:: SPOR(:)         => NULL() ! surface orography.

! -   Splitting of the array SPA1,SP5A1

REAL(KIND=JPRB),POINTER:: SPUB(:)         => NULL() ! mean value of U.
REAL(KIND=JPRB),POINTER:: SPVB(:)         => NULL() ! mean value of V.
REAL(KIND=JPRB),POINTER:: SP5UB(:)        => NULL() ! mean value of U.
REAL(KIND=JPRB),POINTER:: SP5VB(:)        => NULL() ! mean value of V.

!*    Spectral arrays spatially filtered
!     SP(X) for (X)

! -   STATE VARIABLES OF THE MODEL

REAL(KIND=JPRB), POINTER :: SPVOR_FLT(:,:) => NULL()! Vorticity (rot)  related filtered.
REAL(KIND=JPRB), POINTER :: SPDIV_FLT(:,:) => NULL()! Divergence (div) related filtered.
REAL(KIND=JPRB),POINTER:: SPUB_FLT(:)      => NULL() ! mean value of gradpsl
REAL(KIND=JPRB),POINTER:: SPVB_FLT(:)      => NULL() ! mean value of gradpsm

!     ------------------------------------------------------------------

TYPE :: TYPE_YOMSP
PRIVATE
REAL(KIND=JPRB),POINTER :: SPA3(:,:,:)     => NULL()
REAL(KIND=JPRB),POINTER :: SPA2(:,:)       => NULL()
REAL(KIND=JPRB),POINTER :: SPAUX(:,:,:)    => NULL()
REAL(KIND=JPRB),POINTER :: SPA1(:,:)       => NULL()
REAL(KIND=JPRB),POINTER :: SP5A3(:,:,:)    => NULL()
REAL(KIND=JPRB),POINTER :: SP5A2(:,:)      => NULL()
REAL(KIND=JPRB),POINTER :: SP5A1(:,:)      => NULL()
REAL(KIND=JPRB),POINTER :: SPA3SAVE(:,:,:) => NULL()
REAL(KIND=JPRB),POINTER :: SPA2SAVE(:,:)   => NULL()
REAL(KIND=JPRB),POINTER :: SPSPSAVE(:)     => NULL()
REAL(KIND=JPRB),POINTER :: SPA3INI(:,:,:)  => NULL()
REAL(KIND=JPRB),POINTER :: SPA2INI(:,:)    => NULL()
REAL(KIND=JPRB),POINTER :: SPA1INI(:,:)    => NULL()

REAL(KIND=JPRB),POINTER:: SPVOR(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SPDIV(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SP5VOR(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5DIV(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SPHV(:,:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SPT(:,:)         => NULL()
REAL(KIND=JPRB),POINTER:: SPSPD(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SPSVD(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SPNHX(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SP5HV(:,:,:)     => NULL()
REAL(KIND=JPRB),POINTER:: SP5T(:,:)        => NULL()
REAL(KIND=JPRB),POINTER:: SP5SPD(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5SVD(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SPGFL(:,:,:)     => NULL()
REAL(KIND=JPRB),POINTER:: SPQ(:,:)         => NULL()
REAL(KIND=JPRB),POINTER:: SPO3(:,:)        => NULL()
REAL(KIND=JPRB),POINTER:: SPL(:,:)         => NULL()
REAL(KIND=JPRB),POINTER:: SPI(:,:)         => NULL()
REAL(KIND=JPRB),POINTER:: SP5GFL(:,:,:)    => NULL()
REAL(KIND=JPRB),POINTER:: SP5Q(:,:)        => NULL()
REAL(KIND=JPRB),POINTER:: SP5O3(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SP5L(:,:)        => NULL()
REAL(KIND=JPRB),POINTER:: SP5I(:,:)        => NULL()

REAL(KIND=JPRB),POINTER:: SPD2D(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SPSP(:)          => NULL()
REAL(KIND=JPRB),POINTER:: SP5D2D(:,:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5SP(:)         => NULL()
REAL(KIND=JPRB),POINTER:: SPEVELT1(:)      => NULL()
REAL(KIND=JPRB),POINTER:: SP5VELT1(:)      => NULL()
REAL(KIND=JPRB),POINTER:: SPC2D(:,:)       => NULL()
REAL(KIND=JPRB),POINTER:: SPOR(:)          => NULL()

REAL(KIND=JPRB),POINTER:: SPUB(:)          => NULL()
REAL(KIND=JPRB),POINTER:: SPVB(:)          => NULL()
REAL(KIND=JPRB),POINTER:: SP5UB(:)         => NULL()
REAL(KIND=JPRB),POINTER:: SP5VB(:)         => NULL()
REAL(KIND=JPRB),POINTER:: SPVOR_FLT(:,:)   => NULL()
REAL(KIND=JPRB),POINTER:: SPDIV_FLT(:,:)   => NULL()
REAL(KIND=JPRB),POINTER:: SPUB_FLT(:)      => NULL()
REAL(KIND=JPRB),POINTER:: SPVB_FLT(:)      => NULL()
END TYPE TYPE_YOMSP

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMSP(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMSP), INTENT(IN) :: T

  SPA3     => T%SPA3 
  SPA2     => T%SPA2 
  SPAUX    => T%SPAUX
  SPA1     => T%SPA1 
  SP5A3    => T%SP5A3
  SP5A2    => T%SP5A2
  SP5A1    => T%SP5A1
  SPA3SAVE => T%SPA3SAVE
  SPA2SAVE => T%SPA2SAVE
  SPSPSAVE => T%SPSPSAVE
  SPA3INI  => T%SPA3INI
  SPA2INI  => T%SPA2INI
  SPA1INI  => T%SPA1INI

  SPVOR    => T%SPVOR
  SPDIV    => T%SPDIV
  SP5VOR   => T%SP5VOR
  SP5DIV   => T%SP5DIV
  SPHV     => T%SPHV
  SPT      => T%SPT
  SPSPD    => T%SPSPD
  SPSVD    => T%SPSVD
  SPNHX    => T%SPNHX
  SP5HV    => T%SP5HV
  SP5T     => T%SP5T
  SP5SPD   => T%SP5SPD
  SP5SVD   => T%SP5SVD
  SPGFL    => T%SPGFL
  SPQ      => T%SPQ
  SPO3     => T%SPO3
  SPL      => T%SPL
  SPI      => T%SPI
  SP5GFL   => T%SP5GFL
  SP5Q     => T%SP5Q
  SP5O3    => T%SP5O3
  SP5L     => T%SP5L
  SP5I     => T%SP5I

  SPD2D    => T%SPD2D
  SPSP     => T%SPSP
  SP5D2D   => T%SP5D2D
  SP5SP    => T%SP5SP
  SPEVELT1 => T%SPEVELT1
  SP5VELT1 => T%SP5VELT1
  SPC2D    => T%SPC2D
  SPOR     => T%SPOR

  SPUB     => T%SPUB
  SPVB     => T%SPVB
  SP5UB    => T%SP5UB
  SP5VB    => T%SP5VB
  SPVOR_FLT  => T%SPVOR_FLT
  SPDIV_FLT  => T%SPDIV_FLT
  SPUB_FLT  => T%SPUB_FLT
  SPVB_FLT  => T%SPVB_FLT

END SUBROUTINE SET_YOMSP


SUBROUTINE SAVE_YOMSP(T)

  IMPLICIT NONE
  TYPE(TYPE_YOMSP), INTENT(OUT) :: T

  T%SPA3     => SPA3 
  T%SPA2     => SPA2 
  T%SPAUX    => SPAUX
  T%SPA1     => SPA1 
  T%SP5A3    => SP5A3
  T%SP5A2    => SP5A2
  T%SP5A1    => SP5A1
  T%SPA3SAVE => SPA3SAVE
  T%SPA2SAVE => SPA2SAVE
  T%SPSPSAVE => SPSPSAVE
  T%SPA3INI  => SPA3INI
  T%SPA2INI  => SPA2INI
  T%SPA1INI  => SPA1INI

  T%SPVOR    => SPVOR
  T%SPDIV    => SPDIV
  T%SP5VOR   => SP5VOR
  T%SP5DIV   => SP5DIV
  T%SPHV     => SPHV
  T%SPT      => SPT
  T%SPSPD    => SPSPD
  T%SPSVD    => SPSVD
  T%SPNHX    => SPNHX
  T%SP5HV    => SP5HV
  T%SP5T     => SP5T
  T%SP5SPD   => SP5SPD
  T%SP5SVD   => SP5SVD
  T%SPGFL    => SPGFL
  T%SPQ      => SPQ
  T%SPO3     => SPO3
  T%SPL      => SPL
  T%SPI      => SPI
  T%SP5GFL   => SP5GFL
  T%SP5Q     => SP5Q
  T%SP5O3    => SP5O3
  T%SP5L     => SP5L
  T%SP5I     => SP5I

  T%SPD2D    => SPD2D
  T%SPSP     => SPSP
  T%SP5D2D   => SP5D2D
  T%SP5SP    => SP5SP
  T%SPEVELT1 => SPEVELT1
  T%SP5VELT1 => SP5VELT1
  T%SPC2D    => SPC2D
  T%SPOR     => SPOR

  T%SPUB     => SPUB
  T%SPVB     => SPVB
  T%SP5UB    => SP5UB
  T%SP5VB    => SP5VB
  T%SPVOR_FLT  => SPVOR_FLT
  T%SPDIV_FLT  => SPDIV_FLT
  T%SPUB_FLT  => SPUB_FLT
  T%SPVB_FLT  => SPVB_FLT

END SUBROUTINE SAVE_YOMSP

END MODULE YOMSP
