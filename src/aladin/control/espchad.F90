SUBROUTINE ESPCHAD(CDCONF)

!**** *ESPCHAD* - Caller for spectral space computations
!                   in the aladin case - adjoint

!     Purpose.
!     --------
!        Prepare for calling spectral space computations by setting
!        up IO-scheme etc. Call ESPCMAD - multi-tasking interface
!        to spectral space computations.

!**   Interface.
!     ----------
!        *CALL* *ESPCHAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   ESPCMAD        - spectral space computations
!     ----------

!                  Called by STEPO and STEPOTL.

!     Reference.
!     ----------
!       ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-02-15 Multitasking along M
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     -----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     -----------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     -----------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------------

#include "espcmad.intfb.h"

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPCHAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTAIONS.
!              --------------------------

!        1.0  Spectral computations multitasked on N

CALL ESPCMAD(CDCONF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCHAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCHAD
