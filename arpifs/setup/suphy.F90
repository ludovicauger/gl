SUBROUTINE SUPHY(KULOUT)

!**** *SUPHY*   - Calls physic specific set-up routines

!     Purpose.
!     --------
!           Calls set-up routines specific to the different physics
!           packages that can be used in the IFS/ARPEGE model

!**   Interface.
!     ----------
!        *CALL* *SUPHY(...)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY, YOEPHY

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        or
!        Documentation ARPEGE (depending on which physics will be used)

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      J.-F. Geleyn for the ARPEGE rewriting.
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      B.Sass        01-June-2006 (call setup for HIRLAM physics)
!     ------------------------------------------------------------------

USE YOMCT0   , ONLY : LR2D
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDYNCORE, ONLY: LAQUA, LDYNCORE

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suphec.intfb.h"
#include "suphmf.intfb.h"
#include "sumts.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPHY',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Call initialization of specific physics' commons.
!              -------------------------------------------------

!*       1.1   Meteo-France Physics
!              --------------------

CALL SUPHMF(KULOUT)

!*       1.2   ECMWF Physics
!              -------------

IF (.NOT.LR2D.AND..NOT.(LDYNCORE.AND..NOT.LAQUA)) THEN
  CALL SUPHEC(KULOUT)
ENDIF

!     ------------------------------------------------------------------

!*       3.    Initialize "model to satellite" RTTOV parameters.
!              ------------------------------------------------

CALL SUMTS

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPHY',1,ZHOOK_HANDLE)
END SUBROUTINE SUPHY
