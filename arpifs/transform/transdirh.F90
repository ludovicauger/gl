SUBROUTINE TRANSDIRH(CDCONF)

!**** *TRANSDIRH * - Direct transforms

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIRH(CDCONF)
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPO/STEPOTL.


!     Externals.
!     ----------
!     TRANSDIR_MDL - transforms for thr model   
!     TRANSDIR_FP  - transforms for Full-Pos   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : 03-08-01 M.Hamrud - GFL introduction

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMOMPDIST , ONLY : LOMPDIST, GPP

IMPLICIT NONE
CHARACTER*9 CDCONF

INTERFACE
#include "transdir_fp.h"
END INTERFACE
!     ------------------------------------------------------------------

IF(CDCONF(8:8) == 'T') THEN
  CALL ABOR1('TRANSDIRH:CDCONF=T NOT CATERED FOR YET')
ENDIF

IF(CDCONF(8:8) /= 'P') THEN
  CALL TRANSDIR_MDL(CDCONF(8:8))
ELSE
  CALL TRANSDIR_FP(GPP)
ENDIF

IF (ALLOCATED(GPP).AND..NOT.LOMPDIST) DEALLOCATE(GPP)

!     ------------------------------------------------------------------

END SUBROUTINE TRANSDIRH








