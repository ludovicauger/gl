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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMOMPDIST , ONLY : LOMPDIST, GPP

IMPLICIT NONE
CHARACTER*9 CDCONF

INTERFACE
#include "etransdir_fp.h"
#include "etransdir_mdl.h"
END INTERFACE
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

END SUBROUTINE ETRANSDIRH

