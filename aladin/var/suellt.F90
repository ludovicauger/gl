SUBROUTINE SUELLT

!**** *SUALLT * - Allocate additional space for trajectory.

!     Purpose.
!     --------
!           Allocate space for the spectral trajectory.
!                      for the mean of the wind in ALADIN
!**   Interface.
!     ----------
!        *CALL* *SUELLT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------
!        Common  YEMDIM
!        Pointer block  YEMSP
!        Pointer block  YEMSPT

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!      Description of the TL and AD for ALADIN

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT  (based on SUALLT)

!     Modifications.
!     --------------
!        Original : 95-07-19
!     Modified: 98-03-25 by C. Fischer and C. Soci - add test for allocations -
!     Modified: 99-11-05 by C. Fischer - prune out NTSPL -
!     Modified: 01-03-16 by C. Fischer - remove ntraje
!     Modified: 03-09-30 by C. Fischer - remove spa1t
!     Modified: 03-09-30 by C. Fischer - suellt becomes obsolete in CY27

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NSTART   ,NSTOP
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL
USE YOMSP    , ONLY : SP5A1    ,SP5UB    ,SP5VB
USE YOMNMIA  , ONLY : NITNMI


IMPLICIT NONE


!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

CALL ABOR1('SUELLT IS OBSOLETE')

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUELLT
