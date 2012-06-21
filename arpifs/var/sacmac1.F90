SUBROUTINE SACMAC1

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
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-11-26
!        M.Hamrud : 95-09-25 New CMA format
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LOBS
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     LOCAL INTEGER SCALARS

!     LOCAL REAL SCALARS

REAL_B :: ZF

!     ------------------------------------------------------------------

!*     1.  EVALUATE COST-FUNCTION.
!          -----------------------

CALL EVCOST(ZF)

!     ------------------------------------------------------------------

!*     2.  SAVE ODB.
!          ---------

IF (LOBS) THEN
  WRITE(NULOUT,'('' ** WRITE-OUT OBS.  '')')
  CALL WRITEOBA
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SACMAC1
