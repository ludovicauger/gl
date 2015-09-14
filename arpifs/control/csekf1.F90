SUBROUTINE CSEKF1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *CSEKF1*  - Controls EKF job at level 1.

!     Purpose.
!     --------
!           Controls the EKF job at level 1.

!**   Interface.
!     ----------
!        *CALL* *CSEKF1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation, tbd

!     Externals.
!     ----------
!        SU1YOM  - initialize level 1 commons
!        SUOBSC1 - set up observations
!        CSEKF2  - control EKF job at level 2

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Matthias Drusch and Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 17-01-07
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "csekf2.intfb.h"
#include "dealxmo.intfb.h"
#include "su1yom.intfb.h"

!      -----------------------------------------------------------------

!*       1.    Initialize YOMCT1.
!              ------------------

IF (LHOOK) CALL DR_HOOK('CSEKF1',0,ZHOOK_HANDLE)
CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

! This part may be introduced later on ...
!      -----------------------------------------------------------------
!*       2.    set up observations (LOBSC1)
!              ----------------------------

!IF(LOBSC1) THEN
!  CALL SUOBSC1
!ENDIF

!      -----------------------------------------------------------------

!*       3.    Call level 2 control routine.
!              -----------------------------

CALL CSEKF2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
CALL DEALXMO(YDFIELDS%YRGFL,YDFIELDS%YRGMV)

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CSEKF1',1,ZHOOK_HANDLE)
END SUBROUTINE CSEKF1
