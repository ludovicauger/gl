SUBROUTINE UPSPEC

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LOBSC1, LECMWF
USE YOMRIP   , ONLY : YRRIP
USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : NUPTRA, LREABVEC
USE YOMSP    , ONLY : SPA3

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "rdfpinc.intfb.h"
#include "stepo.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UPSPEC',0,ZHOOK_HANDLE)
ASSOCIATE(NSTART=>YRRIP%NSTART)
!     ------------------------------------------------------------------

!*       1.    Read/write spectral arrays from previous variational file.
!              ----------------------------------------------------------

IF (.NOT.LOBSC1) CALL ABOR1('UPSPEC: ONLY LOBSC1=TRUE SUPPORTED')

NSTEP=NSTART

IF (LECMWF) THEN
  IF (NUPTRA>0) CALL rdfpinc
ELSE
  IF (NUPTRA>0) THEN
    call rdfpinc
  ELSE
    CALL STEPO('T00000000', SPA3)
  ENDIF
ENDIF
IF (NUPTRA == 0 .AND. LREABVEC) THEN
  call rdfpinc
ENDIF

!     -----------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UPSPEC',1,ZHOOK_HANDLE)
END SUBROUTINE UPSPEC
