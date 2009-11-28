SUBROUTINE ETRANSDIRH(CDCONF)

!**** *TRANSDIRH * - Direct transforms

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIRH
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPO/STEPOTL.

!     Externals.
!     ----------
!     ETRANSDIR_MDL - transforms for thr model   
!     ETRANSDIR_FP  - transforms for Full-Pos   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : 02-09-30 P. Smolikova (GPPAUX for d4 in NH)
!                   03-09-30 Y. Seity (phasing for AL27)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 AL29 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMOMPDIST , ONLY : LOMPDIST, GPP

!     ------------------------------------------------------------------

IMPLICIT NONE
CHARACTER(LEN=9),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etransdir_fp.intfb.h"
#include "etransdir_mdl.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRH',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(CDCONF(8:8) == 'T') THEN
  CALL ABOR1('TRANSDIRH:CDCONF=T NOT CATERDE FOR YET')
ENDIF
IF(CDCONF(8:8) /= 'P') THEN
  CALL ETRANSDIR_MDL(CDCONF=CDCONF(8:8))
ELSE
  CALL ETRANSDIR_FP(GPP)
ENDIF

IF (ALLOCATED(GPP).AND..NOT.LOMPDIST) DEALLOCATE(GPP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRH',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSDIRH

