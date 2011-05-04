SUBROUTINE SCAN2H(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,NPROC
USE YOMLDDH  , ONLY : LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,LHDOUP
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL   ,LFINDVSEP
USE MPL_MODULE, ONLY : MPL_ALLREDUCE

!**** *SCAN2H* - Caller for SCAN2M*

!     Purpose.
!     --------
!        Prepare for calling SCAN2M.
!        Calls SCAN2M - interface to grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2H(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2M  - comp. in grid-point space
!     ----------   
!                  ZERODDH - zero DDH fields
!                  USER_CLOCK - timing

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud  *ECMWF*
!      Original : 93-03-01

!     Modifications.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + rm IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad 04-11-15: debugging in enhanced diffusion + minor cleanings
!      20-Feb-2005 J. Vivoda     2D vertical model fix
!      K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

LOGICAL :: LLDUM, LLVFP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ini1scan2m.intfb.h"
#include "scan2m.intfb.h"
#include "zeroddh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2H',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT SPACE.
!              -------------------------------------------

!*    1.1   INITIAL SETTINGS

IF (NCONF == 1.OR.NCONF==302) THEN
  IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) CALL ZERODDH
ENDIF

!*    1.2   ALLOCATE AUXILIARY BUFFER FOR PRESSURE LEVEL POST PROCESSING

CALL INI1SCAN2M(CDCONF,NCONF,LLDUM,LLDUM,LLVFP,LLDUM,LLDUM)

!*    1.3   CALLS GRID-POINT CALCULATIONS

CALL SCAN2M(CDCONF)

!*    1.4   COMMUNICATE NVSEPC AND NVSEPL

IF (NPROC > 1.AND.LFINDVSEP) THEN
  CALL GSTATS(521,0)
  CALL MPL_ALLREDUCE(NVSEPC,'MAX',CDSTRING='SCAN2H:')
  CALL MPL_ALLREDUCE(NVSEPL,'MAX',CDSTRING='SCAN2H:')
  CALL GSTATS(521,1)
ENDIF

8 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2H',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2H
