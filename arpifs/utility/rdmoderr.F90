SUBROUTINE RDMODERR(YDGEOMETRY,CDFILE,YDSPERR,YDGPERR)

!   Purpose.
!   --------
!     Read model error control variable in GRIB format.

!   Author.
!   -------
!     Y. Tremolet
!     Original   03-01-16

!   Modifications.
!   --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write
!        G. Radnoti    22-Nov-2006 Make YDGPERR optional 
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMRIP   , ONLY : YRRIP
USE YOMMODERR, ONLY : TSTEP_ERR, LSCALERR, SPCTLMODERR, SPGPMODERR
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, SELF_MUL, SPECTRAL_NORM_LEVS

! ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
CHARACTER(LEN=*), INTENT(IN) :: CDFILE
TYPE(SPECTRAL_FIELD) , INTENT(INOUT) :: YDSPERR
TYPE(GRIDPOINT_FIELD), OPTIONAL,  INTENT(INOUT) :: YDGPERR

! ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZH, ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "read_spec_grib.intfb.h"
#include "spec_split.intfb.h"
#include "spec2grid.intfb.h"

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDMODERR',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(TSTEP=>YRRIP%TSTEP)
! ------------------------------------------------------------------

! Read file
CALL READ_SPEC_GRIB(YDGEOMETRY%YRMP,CDFILE,SPCTLMODERR)

! Model error is per hour in file. It might have to be converted
! to be per time-step.
IF (LSCALERR) THEN
  IF (TSTEP_ERR/=0.0_JPRB) THEN
    ZH = TSTEP_ERR/3600.0_JPRB
  ELSE
    ZH = TSTEP/3600.0_JPRB
  ENDIF
  CALL SELF_MUL(SPCTLMODERR,ZH)
ENDIF

! Print norms
CALL SPECTRAL_NORM_LEVS(SPCTLMODERR,'RDMODERR')

! Convert to proper SP/GP arrays
IF (PRESENT(YDGPERR)) THEN
  CALL SPEC_SPLIT(SPCTLMODERR,YDSPERR,SPGPMODERR)
  CALL SPEC2GRID(YDGEOMETRY,SPGPMODERR,YDGPERR)
ELSE
  YDSPERR=SPCTLMODERR
ENDIF

! ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE RDMODERR
