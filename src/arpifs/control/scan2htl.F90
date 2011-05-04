SUBROUTINE SCAN2HTL(CDCONF)

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!**** *SCAN2HTL* - Caller for SCAN2MTL

!     Purpose.
!     --------
!        Prepare for calling SCAN2MTL by setting
!        up IO-scheme etc. Call SCAN2MTL - multi-tasking interface
!        to Fourier and grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2HTL(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MTL  - comp. in fourier/grid-point space
!     ---------- 

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud  *ECMWF*
!      Original : 93-03-01

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "scan2mtl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2HTL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL SCAN2MTL(CDCONF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2HTL',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2HTL

