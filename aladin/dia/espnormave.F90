SUBROUTINE ESPNORMAVE(KLEVXG,PNORM,PMEAN,PAVE)

#include "tsmbkind.h"

USE YOMGSTATS, ONLY : LSYNCSTATS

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
!        PNORM   : Average Vor/Div contribution for each level
!        PMEAN   : Average mean wind contribution for each level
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
!  Ryad El Khatib : 03-05-19 B-level distribution
!     A. Bogatchev: 03-09-25 Phasing to CY26_r4
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)    :: KLEVXG
REAL_B,    INTENT(IN)    :: PMEAN(KLEVXG)
REAL_B,    INTENT(INOUT) :: PNORM(KLEVXG)
REAL_B,    INTENT(OUT)   :: PAVE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV

!     ------------------------------------------------------------------
IF (.NOT.LSYNCSTATS) CALL GSTATS(1950,0)

DO JLEV=1,KLEVXG
  PNORM(JLEV)=PNORM(JLEV)+PMEAN(JLEV)
ENDDO
PAVE=SUM(PNORM(1:KLEVXG))
PAVE=PAVE/REAL(KLEVXG,JPRB)

IF (.NOT.LSYNCSTATS) CALL GSTATS(1950,1)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPNORMAVE
