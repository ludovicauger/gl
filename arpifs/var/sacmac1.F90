SUBROUTINE SACMAC1(YDDIMF,YDODB,YDGEOMETRY,PFJPCOST,YDJOT)

!**** *SACMAC1*  - Save ODB files in configuration NCONF=1.

!     Purpose.
!     --------
!           Save ODB files in configuration NCONF=1

!**   Interface.
!     ----------
!        *CALL* *SACMAC1 (from CNT1)

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   WRITEOBA  - Write out ODB
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel Thepaut  *ECMWF* 92-11-26

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M. Rennie     11-Feb-2014 EVCOST not called when LAEOLUSAMD true      
!     ------------------------------------------------------------------

USE YOMDIMF      , ONLY : TDIMF
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0   , ONLY : LOBS, LMONITORING
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : LAEOLUSAMD
USE DBASE_MOD, ONLY : DBASE

IMPLICIT NONE

TYPE(TDIMF)       ,INTENT(INOUT) :: YDDIMF
CLASS(DBASE)      ,INTENT(INOUT) :: YDODB
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFJPCOST
TYPE(JO_TABLE)    ,INTENT(INOUT) :: YDJOT

REAL(KIND=JPRB) :: ZF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "evcost.intfb.h"
#include "writeoba.intfb.h"
#include "monitoring_summary.intfb.h"

!     ------------------------------------------------------------------

!*     1.  EVALUATE COST-FUNCTION
!          ----------------------

IF (LHOOK) CALL DR_HOOK('SACMAC1',0,ZHOOK_HANDLE)

IF (LAEOLUSAMD) THEN
  ! Don't evaluate cost function
ELSE
  ! Don't evaluate cost function for SMOS (not in 4DVAR analysis)
  IF (.NOT. LMONITORING) THEN
    CALL EVCOST(YDGEOMETRY,YDDIMF,ZF,PFJPCOST,YDJOT)
  ELSE
    CALL MONITORING_SUMMARY
  ENDIF 
ENDIF

!     ------------------------------------------------------------------

!*     2.  SAVE ODB.
!          ---------

IF (LOBS) THEN
  WRITE(NULOUT,'('' ** WRITE-OUT OBS.  '')')
  CALL WRITEOBA(YDODB,YDGEOMETRY)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SACMAC1',1,ZHOOK_HANDLE)
END SUBROUTINE SACMAC1
