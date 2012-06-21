SUBROUTINE SACMAC1

!**** *SACMAC1*  - Save CMA files in configuration NCONF=1.

!     Purpose.
!     --------
!           Save CMA files in configuration NCONF=1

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

!     Externals.   WRITEOBA  - Write out CMA file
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
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
USE YOMCUN   , ONLY : CMAFILES
USE YOMECTAB , ONLY : NTSLPT


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IADDRC, JCMNUM

!     LOCAL REAL SCALARS
REAL_B :: ZF


!     ------------------------------------------------------------------

!*     1.  EVALUATE COST-FUNCTION.
!          -----------------------

CALL EVCOST(ZF)

!     ------------------------------------------------------------------

!*     2.  SAVE CMA FILES.
!          ---------------

IF (LOBS) THEN
  WRITE(NULOUT,'('' ** WRITE-OUT OBS. (CMA) '')')
  IADDRC=NTSLPT(1)+1
  CALL WRITEOBA(NCMAFL(1),CMAFILES(1),IADDRC)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SACMAC1
