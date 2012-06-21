SUBROUTINE ARCHFP


#include "tsmbkind.h"

USE YOMFPC   , ONLY : LFPBACK

#ifdef DOC

!**** *ARCHFP*  - truncates the high resolution trajectory via full pos

!     Purpose.
!     --------
!     CONTROLS THE ARCHIVE OF THE HIGH RES FIELD VIA FULL POS

!**   Interface.
!     ----------
!        *CALL* *ARCHFP

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by UPSPEC.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *CNRM/METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-08-29
!        Modified : 97-05   L. Dragulanescu for ALADIN 
!        R. El Khatib 99-02-05 ESPNORMSM => SPNORM
#endif
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER*1 CLCONF(9)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ITIME

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLOVER



!      -----------------------------------------------------------

!*    1.    Initialize
!           ----------

ITIME=_ZERO_
CLCONF='000000000'
CALL SU4FPOS(.TRUE.,.FALSE.,.FALSE.,ITIME)

!      -----------------------------------------------------------

!*    2.    Actual archiving.
!           ----------------

CALL SPNORM(0)
CALL CPREP4(CLCONF,LFPBACK,LLOVER)
IF(.NOT.LLOVER) RETURN

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ARCHFP
