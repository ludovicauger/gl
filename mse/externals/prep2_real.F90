SUBROUTINE PREP2_REAL (YDSC, YDGEOMETRY,CDFILE)

!         CDFILE : climatology filenames

!**** *PREP2_REAL*  - Read target PGD on final Fullpos distribution

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-10-2014
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      R. El Khatib 22-mar-2016 Climatology filenames in argument


USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE MODD_IO_SURF_ARO, ONLY : SURFEX_FIELD_BUF_CACHE

IMPLICIT NONE

TYPE (SURFEX_FIELD_BUF_CACHE), INTENT (INOUT) :: YDSC
TYPE (GEOMETRY),               INTENT (IN)    :: YDGEOMETRY
CHARACTER(LEN=*), INTENT(IN)                  :: CDFILE(:)

#include "rdclimosfx.h"

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('PREP2_REAL',0,ZHOOK_HANDLE)

CALL RDCLIMOSFX (YDSC, YDGEOMETRY,CDFILE)

IF (LHOOK) CALL DR_HOOK ('PREP2_REAL',1,ZHOOK_HANDLE)

END SUBROUTINE PREP2_REAL
