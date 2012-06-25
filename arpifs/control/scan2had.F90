SUBROUTINE SCAN2HAD(CDCONF)

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *SCAN2HAD* - Caller for SCAN2MAD

!     Purpose.
!     --------
!        Prepare for calling SCAN2MAD by setting
!        up IO-scheme etc. Call SCAN2MAD - multi-tasking interface
!        to Fourier and grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2HAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MAD  - comp. in fourier/grid-point space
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

#include "scan2mad.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2HAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT SPACE.
!              -------------------------------------------

CALL SCAN2MAD(CDCONF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2HAD',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2HAD
