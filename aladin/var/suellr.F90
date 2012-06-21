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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE


!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
IF (LHOOK) CALL DR_HOOK('SUELLR',0,ZHOOK_HANDLE)
CALL ABOR1('SUELLR IS OBSOLETE')

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUELLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUELLR
