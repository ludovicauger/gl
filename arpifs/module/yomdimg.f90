MODULE YOMDIMG

#include "tsmbkind.h"

USE PARDIMG


IMPLICIT NONE

SAVE

!**----------------------------------------------------------------
!**  /YOMDIMG/  W. HECKLEY                 90/07/04
!**                   P. MOLL                    90/17/12
!**                   P. MOLL                    91/01/03
!**                   P. MOLL                    91/01/28
!**
!**  DIMENSIONS OF ARRAYS RELATED TO FIRST GUESS CONSTRAINT
!**  AND TO CANARI OI.
!     ------------------------------------------------------------------

!*    Dimensions of model working arrays

! NGE3D :  number of 3D fields in the guess errors (CANARI)
! NGE2D :  number of 2D fields in the guess errors (CANARI)
! NEMMO :  number of 3D fields in the guess errors at obs points (CANARI)
! NEMSO :  number of 2D fields in the guess errors at obs points (CANARI)

! === POSITIONING IN THE GRID POINT ARRAY ===


INTEGER_M :: NGERGB(0:JPGE3D)
INTEGER_M :: NGERGE(0:JPGE3D)
INTEGER_M :: NEMMOB(0:JPNEMO)
INTEGER_M :: NEMMOE(0:JPNEMO)
INTEGER_M :: NGERSB(0:JPGE2D)
INTEGER_M :: NGERSE(0:JPGE2D)
INTEGER_M :: NEMSOB(0:JPNESO)
INTEGER_M :: NEMSOE(0:JPNESO)


!  Position    Pointee         Description
!     0        GERRG           generic
!     1        EPHI            geopotentiel
!     2        EHU             relative humidity

!  Position    Pointee         Description
!     0        EMMOP           generic
!     1        EMMZ            geopotentiel
!     2        EMMH            relative humidity

!  Position    Pointee         Description
!     0        GERSG           generic
!     1        ESST            sea surface temperature

!  Position    Pointee         Description
!     0        EMSOP           generic
!     1        EMMST           sea surface temperature


INTEGER_M :: NDUMG

INTEGER_M :: NGE3D
INTEGER_M :: NEMMO
INTEGER_M :: NGE2D
INTEGER_M :: NEMSO

!     ------------------------------------------------------------------
END MODULE YOMDIMG
