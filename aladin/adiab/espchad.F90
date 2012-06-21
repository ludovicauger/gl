SUBROUTINE ESPCHAD(CDCONF)


#include "tsmbkind.h"


#ifdef DOC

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
!     -----------------------------------------------------------------
#endif


IMPLICIT NONE



CHARACTER*1 CDCONF
EXTERNAL ESPCMAD

!     LOCAL INTEGER SCALARS

!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTAIONS.
!              --------------------------


!        1.0  Spectral computations multitasked on N

CALL ESPCMAD(CDCONF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPCHAD
