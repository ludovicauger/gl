MODULE YOMDYNA

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------

!=========== VARIABLES IN NON-HYDROSTATIC MODEL ===============================

! NVDVAR : switch for type of variable used for pseudo vertical divergence
!         0: d_hat = -g (pisi/(msi.R.Tsi)) d_parc w/d_parc eta
!         1: d1 = -g (pisi/(msi.R.T)) d_parc w/d_parc eta
!         2: d2 = -g (pi/(m.R.T)) d_parc w/d_parc eta
!         3: d3 = -g (p/(m.R.T)) d_parc w/d_parc eta
!         4: d4 = d3 + X = d3 + (p/m.R.T) nabla_phi d_parc V/d_parc eta

! LGWADV: .T. => "vwv" prognostic variable in NH model is "g*w"
!                (but the variable which is transformed into spectral
!                space is "d_nvdvar").
!         .F. => "vwv" prognostic variable in NH model is "d_nvdvar".

INTEGER_M :: NVDVAR
LOGICAL :: LGWADV

! ----------------------------------------------------------------------
END MODULE YOMDYNA
