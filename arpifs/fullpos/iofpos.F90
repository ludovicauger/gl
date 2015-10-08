SUBROUTINE IOFPOS(YDGEOMETRY,YDSURF,CDW)

!**** *IOFPOS*  - Controls Fullpos I/Os

!     Purpose.
!     --------
!        CONTROLS THE POST-PROCESSING.

!**   Interface.
!     ----------
!        *CALL* *IOFPOS(CDW)

!        Explicit arguments :
!        --------------------
!         CDW : configuration of I/Os for post-processing (in)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Ryad El Khatib  *Meteo-France*
!      Original : 10-Aug-2012 from IOPACK

! Modifications
! -------------
!       R. El Khatib 25-Apr-2012 Bugfix for Mercator projection
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 09-Aug-2013 preemptive mpi barrier
!      R. El Khatib 26-Jun-2014 Bugfix since Fullpos-2 : ESPFP should be called only
!      when the horizontal interpolations subroutines are not called, and not in
!      the very specific case of the conf. 928 where a wind fields reduction is
!      bypassed in the spectral transforms (second part).
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : NOUTTYPE
USE YOMCT0   , ONLY : LFDBOP   ,LARPEGEF ,NCONF, NFPOS
USE YOMFPC   , ONLY : CFPFMT
USE YOMFPG   , ONLY : FPRPK
USE MPL_MODULE, ONLY: MPL_BARRIER

!      -----------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDW
LOGICAL :: LLFDBOP
INTEGER(KIND=JPIM) :: IOUTTYPE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "espfp.intfb.h"
#include "wrhfp.intfb.h"
#include "wrsfp.intfb.h"
#include "wrmlfp.intfb.h"
#include "wrplfp.intfb.h"
#include "abor1.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('IOFPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       8.    IO
!              --

IF (LARPEGEF) THEN
  IF (NFPOS==2) THEN
    IF (CFPFMT == 'MODEL' .AND. SIGN(1._JPRB,FPRPK) > 0._JPRB) THEN
      CALL ESPFP
    ENDIF
    CALL WRSFP(YDGEOMETRY,YDSURF,CDW)
  ELSE
    CALL WRHFP(YDGEOMETRY,YDSURF,CDW)
  ENDIF
ELSE
  IF(NCONF/100 == 1) THEN
    LLFDBOP=LFDBOP
    LFDBOP=.FALSE.
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
  ENDIF 
  IF (CDW == 'E') THEN
    CALL WRPLFP(YDGEOMETRY,'p')
  ELSEIF (CDW == 'Y') THEN
    CALL WRPLFP(YDGEOMETRY,'v')
  ELSEIF (CDW == 'M') THEN
    CALL WRPLFP(YDGEOMETRY,'t')
  ELSEIF (CDW == 'H') THEN
    CALL ABOR1('IOFPOS : Flight levels I/Os not written')
  ELSEIF (CDW == 'K') THEN
    CALL ABOR1('IOFPOS : isothermic levels I/Os not written')
  ELSE
    CALL WRMLFP(YDGEOMETRY,YDSURF,CDW,.FALSE.)
  ENDIF
  IF(NCONF/100 == 1) THEN
    LFDBOP=LLFDBOP
    NOUTTYPE=IOUTTYPE
  ENDIF
ENDIF

! Load imbalance absorber
CALL MPL_BARRIER(CDSTRING='IOFPOS:')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('IOFPOS',1,ZHOOK_HANDLE)

END SUBROUTINE IOFPOS
