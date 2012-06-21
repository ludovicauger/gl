MODULE PTRFPB2


#include "tsmbkind.h"

USE PARFPOS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Auxilary 'surface' grid point fields used for horizontal post-processing

!     NFPVT0 : Number of Auxilary 'surface' grid point fields
!     CFPVT0 : names of auxilary surface grid point fields
!     Field pointers : 
!     MATS0  : output surface temperature
!     MATSI  : interpolated surface temperature
!     MAHS0  : output surface relative moisture
!     MASDO  : Standart deviation of orography (times g)
!     MADOU  : zonal component of topography pricipal axis
!     MADOV  : meridian component of topography pricipal axis
!     MAACT  : interpolated land-sea mask
!     MAFIS  : interpolated surface geopotential
!     MAU2M  : cls U
!     MAV2M  : cls V
!     MAT2M  : cls temperature
!     MAQ2M  : cls relative moisture
!     MASD0  : for snow depth
!     MASW0  : surface water content
!     MASF0  : surface frost
!     MAHV0  : resistance to evapotranspiration
!     MASR0  : model dynamical surface roughness length
!     MAUGU  : gusts U direction
!     MAVGU  : gusts V direction
!     MATXI  : Tx-Tcls
!     MATNI  : Tn-Tcls
!     MATR0  : model thermal surface roughness length
!     MAHXI  : HUx-HUcls
!     MAHNI  : HUn-HUcls

CHARACTER*16 CFPVT0(JPOSVSO)

INTEGER_M :: NFPVT0

INTEGER_M :: MATS0
INTEGER_M :: MAHS0
INTEGER_M :: MATSI
INTEGER_M :: MASDO
INTEGER_M :: MADOU
INTEGER_M :: MADOV
INTEGER_M :: MAACT
INTEGER_M :: MAFIS
INTEGER_M :: MAU2M
INTEGER_M :: MAV2M
INTEGER_M :: MAT2M
INTEGER_M :: MAQ2M
INTEGER_M :: MASD0
INTEGER_M :: MASW0
INTEGER_M :: MASF0
INTEGER_M :: MAHV0
INTEGER_M :: MASR0
INTEGER_M :: MAUGU
INTEGER_M :: MAVGU
INTEGER_M :: MATXI
INTEGER_M :: MATNI
INTEGER_M :: MATR0
INTEGER_M :: MAHNI
INTEGER_M :: MAHXI

!     ------------------------------------------------------------------
END MODULE PTRFPB2
