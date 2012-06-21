SUBROUTINE SUELLR

!**** *SUALLT * - Allocate additional space for first guess.

!     Purpose.
!     --------
!                      for the mean of the wind in ALADIN
!**   Interface.
!     ----------
!        *CALL* *SUELLR*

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
!        Liviu DRAGULANESCU  (based on suallr of Arpege)

!     Modifications.
!     --------------
!        Original : 97-04-29
!        Modified : 98-12-02 C. Fischer - remove test on ICONF
!        Modified : 03-09-30 C. Fischer - suellr obsolete (see suallr)


!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL
USE YOMSP    , ONLY : SP7A1    ,SP7UB    ,SP7VB


IMPLICIT NONE


!     LOCAL INTEGER SCALARS


!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

CALL ABOR1('SUELLR IS OBSOLETE')

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUELLR
