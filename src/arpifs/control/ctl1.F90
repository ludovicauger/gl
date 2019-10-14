SUBROUTINE CTL1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)

!**** *CTL1*  - Controls the job to test tangent linear at linear 1.

!     PURPOSE.
!     --------
!           CONTROLS THE JOB AT LEVEL 1.
!           TEST OF THE TANGENT LINEAR

!**   INTERFACE.
!     ----------
!        *CALL* *CTL1

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        NONE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.     TESTLI - LEVEL 2 CONTROL ROUTINE FOR TEST OF TAN. LIN.
!     ----------     SU1YOM - INITIALIZE LEVEL 1 COMMONS

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Patrck Moll  *DMN*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-04-15
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS

!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE PARKIND1     , ONLY : JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT1       , ONLY : N1POS, N1GDI, N1SDI
USE VARBC_CLASS  , ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to TESTLIEVOL
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)   ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "su1yom.intfb.h"
#include "testli.intfb.h"
#include "testlievol.intfb.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZE YOMCT1.
!              ------------------

IF (LHOOK) CALL DR_HOOK('CTL1',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDEPHLI=>YDMODEL%YRML_PHY_SLIN%YREPHLI)

ASSOCIATE(LTLEVOL=>YDEPHLI%LTLEVOL)
CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
IF (LTLEVOL) THEN
  N1POS=1
ELSE
  N1POS=0
ENDIF

N1GDI=0
N1SDI=1
!      ------------------------------------------------------------------

!*       2.    CALL LEVEL 2 CONTROL ROUTINE.
!              -----------------------------

IF (LTLEVOL) THEN
  CALL TESTLIEVOL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
ELSE
  CALL TESTLI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
ENDIF

!      ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CTL1',1,ZHOOK_HANDLE)
END SUBROUTINE CTL1
