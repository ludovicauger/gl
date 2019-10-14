SUBROUTINE UPSPEC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)

!**** *UPSPEC*  - Updates spectral arrays (NCONF=131).

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *UPSPEC

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel Thepaut *ECMWF*  92-12-25

!     Modifications.
!     --------------
!      Y.Tremolet  : 02-05-21 Cleanup
!      Y.Tremolet  : 02-08-21 Cleanup more
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      G. Radnoti    21-Jun-2007 Allow late4dstart for overlapping long windows
!      K. Yessad (July 2014): Move some variables.
!      A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!      O. Marsden   August 2016  Removed use of SPA3

!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LOBSC1, LECMWF
USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : NUPTRA, LREABVEC
USE VARBC_CLASS, ONLY : CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to RDFPINC
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "rdfpinc.intfb.h"
#include "stepo.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UPSPEC',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDRIP=>YDMODEL%YRML_GCONF%YRRIP)

ASSOCIATE(NSTART=>YDRIP%NSTART)
!     ------------------------------------------------------------------

!*       1.    Read/write spectral arrays from previous variational file.
!              ----------------------------------------------------------

IF (.NOT.LOBSC1) CALL ABOR1('UPSPEC: ONLY LOBSC1=TRUE SUPPORTED')

NSTEP=NSTART

IF (LECMWF) THEN
  IF (NUPTRA>0) CALL RDFPINC(YDGEOMETRY,YDGFL,YDSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)
ELSE
  IF (NUPTRA>0) THEN
    CALL RDFPINC(YDGEOMETRY,YDGFL,YDSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)
  ELSE
    CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'T00000000')
  ENDIF
ENDIF
IF (NUPTRA == 0 .AND. LREABVEC) THEN
  CALL RDFPINC(YDGEOMETRY,YDGFL,YDSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)
ENDIF

!     -----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UPSPEC',1,ZHOOK_HANDLE)
END SUBROUTINE UPSPEC
