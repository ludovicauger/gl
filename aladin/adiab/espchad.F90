SUBROUTINE ESPCHAD(CDCONF)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NTASKS   ,LMLTSK
USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC

#ifdef DOC

!**** *ESPCHAD* - Caller for spectral space computations
!                   in the aladin case - adjoint

!     Purpose.
!     --------
!        Prepare for calling spectral space computations by setting
!        up IO-scheme etc. Call ESPCM - multi-tasking interface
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
INTEGER_M :: JROC

!     ------------------------------------------------------------------

!*       1.    CALL SPECTRAL COMPUTAIONS.
!              --------------------------


!        1.0  Spectral computations multitasked on N

M=0
IF(LMLTSK) THEN
  DO JROC=1,NTASKS-1
    NTSKCA(3,JROC)=JROC
    NTSKCA(5,JROC)=NSTKSZ
    NTSKCA(7,JROC)=NSTKINC
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),ESPCMAD,CDCONF)
#else
    CALL TSKSTART(NTSKCA(1,JROC),ESPCMAD,CDCONF)
#endif
  ENDDO

  CALL ESPCMAD(CDCONF)

  DO JROC=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JROC))
  ENDDO
ELSE
  CALL ESPCMAD(CDCONF)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPCHAD
