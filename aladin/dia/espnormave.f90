SUBROUTINE ESPNORMAVE(KLEVXG,LDKINER,PNORM,PAVE)

#include "tsmbkind.h"

USE YEMSP    , ONLY : SPUB     ,SPVB

#ifdef DOC

!**** *ESPNORMAVE* - Averages of norms in spectral space contribution of mean wind - Aladin

!     Purpose.
!     --------
!        To compute the contribution of mean wind to the kinetic energy, and add it to
!        the contribution of vorticity and divergence.
!        Computation for each level and for all levels

!**   Interface.
!     ----------
!        *CALL* *ESPNORMAVE(...)

!        Explicit arguments :
!        --------------------
!        KLEVXG  : number of levels to compute
!        LDKINER : true if kinetic energy computation
!        PNORM   : Average norm for each level
!        PAVE    : Average norm for all levels

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------
!      Called by SPNORMM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 99-02-08
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)    :: KLEVXG
LOGICAL, INTENT(IN)    :: LDKINER
REAL_B,    INTENT(INOUT) :: PNORM(KLEVXG)
REAL_B,    INTENT(OUT)   :: PAVE

REAL_B :: ZNORM(KLEVXG), ZAVE

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV

!     ------------------------------------------------------------------

!*       1.    Computes norm.
!              --------------

IF (LDKINER) THEN
  DO JLEV=1,KLEVXG
    ZNORM(JLEV)=_HALF_*(SPUB(JLEV)*SPUB(JLEV)+SPVB(JLEV)*SPVB(JLEV))
    PNORM(JLEV)=PNORM(JLEV)+ZNORM(JLEV)
  ENDDO
  PAVE=SUM(PNORM(1:KLEVXG))
  PAVE=PAVE/REAL(KLEVXG,JPRB)
ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPNORMAVE
