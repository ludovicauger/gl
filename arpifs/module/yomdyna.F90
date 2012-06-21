MODULE YOMDYNA

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------

!=========== VARIABLES FOR DYNAMICS: FIRST PART ===============================

! NPDVAR : switch for type of variable used for pressure departure
!         0: P_hat = (p-pi)/pisi
!         1: P = (p-pi)/pi
!         2: q_hat = ln(p/pi)

! NVDVAR : switch for type of variable used for pseudo vertical divergence
!         0: d_hat = -g (pisi/(msi.R.Tsi)) d_parc w/d_parc eta
!         1: d1 = -g (pisi/(msi.R.T)) d_parc w/d_parc eta
!         2: d2 = -g (pi/(m.R.T)) d_parc w/d_parc eta
!         3: d3 = -g (p/(m.R.T)) d_parc w/d_parc eta
!         4: d4 = d3 + X = d3 + (p/m.R.T) nabla_phi d_parc V/d_parc eta

! ND4SYS : switch for the system of prognostic equations used
!          in case that NVDVAR=4 (it has value between 1 and 4)

! LGWADV: .T. => "vwv" prognostic variable in NH model is "g*w"
!                (but the variable which is transformed into spectral
!                space is "d_nvdvar").
!         .F. => "vwv" prognostic variable in NH model is "d_nvdvar".
! LRDBBC: .T. if S.-L. diagnostic BBC active for NH (if LSLAG=.T. only)
!         .F. if eulerian development of NH  BBC in LSLAG.

! LNEWHDU: .T. => "ideal"  spectral Horizontal Diffusion Unified
!          .F. => "approx" spectral Horizontal Diffusion Unified 
!             (for the stretched global model, see Benard's note)

! LSLHD:  switch for semi-Lagrangian diffusion (uses the diffusive
!         properties of some semi-Lagrangian interpolators).

! ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: NPDVAR
INTEGER(KIND=JPIM) :: NVDVAR
INTEGER(KIND=JPIM) :: ND4SYS
LOGICAL :: LGWADV
LOGICAL :: LRDBBC
LOGICAL :: LNEWHDU
LOGICAL :: LSLHD

! ----------------------------------------------------------------------
END MODULE YOMDYNA
