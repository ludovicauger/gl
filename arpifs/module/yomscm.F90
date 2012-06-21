MODULE YOMSCM


#include "tsmbkind.h"

IMPLICIT NONE

SAVE
!
!-------------------------------------------------
! SCM: extraction of Single Column Model profiles from 3D model.
!-------------------------------------------------
!
! NFRSCM
! NSCMTS
!
! NSCM_SPACE_S < 0: choose one profile over -NSCM_SPACE_S.
! NSCM_SPACE_S = 0: choose profiles close to the location
!                   given by (GSCM_LON1,GSCM_LAT1) (in rad).
! NSCM_SPACE_S = 1: choose profiles inside a given box (in (lon, lat)).
! NSCM_SPACE_S = 10: choose profiles depending on physical output,
! for example precipitating profiles.
!-------------------------------------------------
!
! NSCM_SPACE_S: kind of space sampling.
!
! NSCM_SPACE_S < 0: choose one profile over -NSCM_SPACE_S.
! NSCM_SPACE_S = 0: choose profiles close to the location
!                   given by (GSCM_LON1,GSCM_LAT1) (in rad).
! NSCM_SPACE_S = 1: choose profiles inside a given box (in (lon, lat)).
! NSCM_SPACE_S = 10: choose profiles depending on physical output,
! for example precipitating profiles.
!-------------------------------------------------
! GSCM_LON1: longitude in rad [-pi,pi].
! GSCM_LON2: longitude in rad [-pi,pi].
! GSCM_LAT1: latitude  in rad [-pi/2,pi/2].
! GSCM_LAT2: latitude  in rad [-pi/2,pi/2].
!-------------------------------------------------
! GSCM_RADIUS: search radius in meters (case NSCM_SPACE_S = 0).
!-------------------------------------------------
!
LOGICAL LGSCM
INTEGER_M :: NFRSCM
INTEGER_M, PARAMETER :: JPNPST=240
INTEGER_M :: NSCMTS(0:JPNPST)
INTEGER_M :: NSCM_SPACE_S
REAL_B :: GSCM_LON1
REAL_B :: GSCM_LON2
REAL_B :: GSCM_LAT1
REAL_B :: GSCM_LAT2
REAL_B :: GSCM_RADIUS
INTEGER_M :: NSCM_ADD_SAMPL

END MODULE YOMSCM
