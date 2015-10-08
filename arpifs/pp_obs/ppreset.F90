SUBROUTINE PPRESET(YDGEOMETRY,KTIME,LDNOPPFIL,CDYFILE)

!**** *PPRESET*  - Reset post-processing setup

!     PURPOSE.
!     --------
!        To reset the post-processing dimensions and arrays

!**   INTERFACE.
!     ----------
!       *CALL* *PPRESET*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KTIME  : time in model

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE* & DAVID DENT *ECMWF*
!      ORIGINAL : 99-10-14 

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 20-Aug-2012 GAUXBUF removed and replaced by HFPBUF
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMFPC   , ONLY : LFPCNT

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIME 
LOGICAL           ,INTENT(OUT)   :: LDNOPPFIL 
CHARACTER(LEN=*)  ,INTENT(INOUT) :: CDYFILE 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "dealfpos.intfb.h"
#include "ppreq.intfb.h"
#include "subfpos.intfb.h"
#include "sufpc.intfb.h"
#include "sufp_ctl.intfb.h"
#include "sufpd.intfb.h"
#include "sufpg.intfb.h"

!*       1. RESET CONTROL VARIABLES
!           -----------------------

IF (LHOOK) CALL DR_HOOK('PPRESET',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NRESOL=>YDDIM%NRESOL)
IF (LFPCNT) THEN
  CALL DEALFPOS(YDGEOMETRY%YRMP)
  CALL PPREQ(KTIME,LDNOPPFIL,CDYFILE)
  LDNOPPFIL=.TRUE.
  CALL SUFPC(YDGEOMETRY,CDYFILE)
  CALL SUFP_CTL(YDGEOMETRY%YRDIMV)
  CALL SUFPD(YDGEOMETRY%YRDIM)
  CALL SUFPG(YDGEOMETRY)
! will work miraculously until input and output geometries differ and
! output spectral transforms are needed. REK
  CALL SUBFPOS(YDGEOMETRY,NRESOL)
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PPRESET',1,ZHOOK_HANDLE)
END SUBROUTINE PPRESET
