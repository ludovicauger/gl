SUBROUTINE WRMODERR(YDGEOMETRY,CDFILE,YDSPERR,YDGPERR,KCOMP)

!   Purpose.
!   --------
!     Save model error in GRIB format.

!   Author.
!   -------
!     Y. Tremolet
!     Original   03-01-16

!   Modifications.
!   --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write
!        Y.Tremolet    15-Jul-2004 Add prints for diagnostics
!        Y.Tremolet    22-Aug-2005 One component at a time
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : CTYPE
USE YOMLUN   , ONLY : NULOUT
USE YOMRIP   , ONLY : YRRIP
USE YOMMODERR ,ONLY : NCOMP_MODERR, LSCALERR, TSTEP_ERR, SPCTLMODERR, SPGPMODERR
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, SELF_MUL, SPECTRAL_NORM_LEVS

! ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
CHARACTER(LEN=*), INTENT(IN) :: CDFILE
TYPE(SPECTRAL_FIELD) , INTENT(IN) :: YDSPERR
TYPE(GRIDPOINT_FIELD), INTENT(IN) :: YDGPERR
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: KCOMP

! ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ICOMP
REAL(KIND=JPRB) :: ZH
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=2) :: CLTYPE

! ------------------------------------------------------------------

#include "write_spec_grib.intfb.h"
#include "grid2spec.intfb.h"
#include "spec_concat.intfb.h"
#include "abor1.intfb.h"

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRMODERR',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(TSTEP=>YRRIP%TSTEP)
! ------------------------------------------------------------------

IF (NCOMP_MODERR>1) THEN
  IF (PRESENT(KCOMP)) THEN
    ICOMP=KCOMP
  ELSE
    CALL ABOR1('WRMODERR: kcomp required when NCOMP_MODERR>1')
  ENDIF
ELSE
  ICOMP=1
  IF (PRESENT(KCOMP)) ICOMP=KCOMP
ENDIF
IF (ICOMP>NCOMP_MODERR) CALL ABOR1('WRMODERR: icomp>NCOMP_MODERR')

! If forcing is time-step dependant, it needs to be normalised.
IF (LSCALERR) THEN
  IF (TSTEP_ERR==0.0_JPRB) THEN
    ZH=3600.0_JPRB/TSTEP
  ELSE
    ZH=3600.0_JPRB/TSTEP_ERR
  ENDIF
ENDIF

CALL GRID2SPEC(YDGEOMETRY,YDGPERR,SPGPMODERR)
CALL SPEC_CONCAT(YDSPERR,SPGPMODERR,SPCTLMODERR)

WRITE(NULOUT,*)'WRMODERR: Writing model error to file ',CDFILE
CALL SPECTRAL_NORM_LEVS(SPCTLMODERR,'WRMODERR')
IF (LSCALERR) CALL SELF_MUL(SPCTLMODERR,ZH)

CLTYPE=CTYPE
CTYPE='me'
CALL WRITE_SPEC_GRIB(YDGEOMETRY,CDFILE,SPCTLMODERR)
CTYPE=CLTYPE

! ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE WRMODERR
