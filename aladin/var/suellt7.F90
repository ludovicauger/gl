SUBROUTINE SUELLT7

!**** *SUELLT7* - Allocate additional space for reference.

!     Purpose.
!     --------
!           Allocate space for the spectral reference.
!                      for the mean of the wind in ALADIN
!**   Interface.
!     ----------
!        *CALL* *SUELLT7*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------
!        Common  YEMDIM
!        Pointer block  YEMSP
!        Pointer block  YEMSPT7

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
!        Claude Fischer CNRM/GMAP/EXT  (based on SUELLT)

!     Modifications.
!     --------------
!        Original : 98-11-05
!        C. Fischer:01-03-16 remove ntraje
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
IF (LHOOK) CALL DR_HOOK('SUELLT7',0,ZHOOK_HANDLE)
CALL ABOR1('SUELLT7 IS OBSOLETE')

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUELLT7',1,ZHOOK_HANDLE)
END SUBROUTINE SUELLT7
