MODULE PTRFPB2


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Auxilary 'surface' grid point fields used for horizontal post-processing

!     NFPVT0 : Number of Auxilary 'surface' grid point fields
!     MATS0  : Pointer for output surface temperature
!     MATSI  : Pointer for interpolated surface temperature
!     MAHS0  : Pointer for output surface relative moisture
!     MASDO  : Pointer for Standart deviation of orography (times g)
!     MADOU  : Pointer for zonal component of topography pricipal axis
!     MADOV  : Pointer for meridian component of topography pricipal axis
!     MADOV  : Pointer for Anisotropy coefficient of topography
!     MAFIS  : Pointer for interpolated surface geopotential

INTEGER_M :: NFPVT0



INTEGER_M :: MATS0
INTEGER_M :: MAHS0
INTEGER_M :: MATSI
INTEGER_M :: MASDO
INTEGER_M :: MADOU
INTEGER_M :: MADOV
INTEGER_M :: MAACT
INTEGER_M :: MAFIS

!     ------------------------------------------------------------------
END MODULE PTRFPB2
