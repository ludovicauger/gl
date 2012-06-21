SUBROUTINE ETRANSDIRH(CDCONF,LDCPL)

!**** *TRANSDIRH * - Direct transforms

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIRH(CDCONF)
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

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMOMPDIST , ONLY : LOMPDIST, GPP

IMPLICIT NONE
CHARACTER*9 CDCONF
LOGICAL LDCPL
INTERFACE
#include "etransdir_mdl.h"
#include "etransdir_fp.h"
END INTERFACE
!     ------------------------------------------------------------------

IF(CDCONF(8:8) == 'T') THEN
  CALL ABOR1('TRANSDIRH:CDCONF=T NOT CATERDE FOR YET')
ENDIF
IF(CDCONF(8:8) /= 'P') THEN
  CALL ETRANSDIR_MDL(CDCONF(8:8),GPP,LDCPL)
ELSE
  CALL ETRANSDIR_FP(GPP)
ENDIF

IF (ALLOCATED(GPP).AND..NOT.LOMPDIST) DEALLOCATE(GPP)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ETRANSDIRH








