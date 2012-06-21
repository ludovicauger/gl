MODULE YOMDYNA

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------

!=========== VARIABLES FOR DYNAMICS: FIRST PART ===============================

! NPDVAR : switch for type of variable used for pressure departure
!         2: q_hat = ln(p/pi)

! NVDVAR : switch for type of variable used for pseudo vertical divergence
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

!          SLHD (= horizontal diffusion using damping properties of some
!          semi-Lagrangian interpolatores) keys
! LSLHD : Internal model switch for semi-Lagrangian diffusion computation
! LSLHD_W   : switch for SLHD of horizontal flow.
! LSLHD_T   : switch for SLHD of temperature.
! LSLHD_SPD : switch for SLHD of (NH) pressure departure.
! LSLHD_SVD : switch for SLHD of (NH) vertical divergence.
! LSLHD_Q   : switch for SLHD of water vapour.
! LSLHD_O3  : switch for SLHD of prognostic ozone.
! LSLHD_PREC: switch for SLHD of precipitating species: rain, snow & graupel.
! LSLHD_CIW : switch for SLHD of cloud ice & water.
! LSLHD_TKE : switch for SLHD of TKE
! LSLHD_V   : switch for SLHD of other GFL variables.

! ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: NPDVAR
INTEGER(KIND=JPIM) :: NVDVAR
INTEGER(KIND=JPIM) :: ND4SYS
LOGICAL :: LGWADV
LOGICAL :: LRDBBC
LOGICAL :: LSLHD
LOGICAL :: LSLHD_W
LOGICAL :: LSLHD_T
LOGICAL :: LSLHD_SPD
LOGICAL :: LSLHD_SVD
LOGICAL :: LSLHD_Q
LOGICAL :: LSLHD_O3
LOGICAL :: LSLHD_PREC
LOGICAL :: LSLHD_CIW
LOGICAL :: LSLHD_TKE
LOGICAL :: LSLHD_V

! ----------------------------------------------------------------------
END MODULE YOMDYNA
