SUBROUTINE SPNORMAVE(KSMAX,PMFG,KDIM1,KLEVXG,LDKINER,PNORM,PAVE)

#ifdef DOC

!**** *SPNORMAVE* - Compute averages of norms in spectral space

!     Purpose.
!     --------
!        Compute the average of norms in spectral space for each level
!        and for all levels

!**   Interface.
!     ----------
!        *CALL* *SPNORMAVE(...)

!        Explicit arguments :
!        --------------------
!        KSMAX   : truncation
!        PMFG    : spectrum for each n
!        KDIM1   : first dimension of input and output arrays PMFG and PNORM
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
!      Called by SPNORMBM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 96-08-08 L.Isaksen   Merged with MP version
!        Modified : 99-02-09 R. El Khatib NSMAX => arg KSMAX
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KSMAX, KDIM1, KLEVXG
LOGICAL, INTENT(IN)  :: LDKINER
REAL_B,    INTENT(IN)  :: PMFG(KDIM1,0:KSMAX)
REAL_B,    INTENT(OUT) :: PNORM(KDIM1), PAVE

!     ------------------------------------------------------------------

!*       1.    Computes norm.
!              --------------

#ifdef SX4
!CDIR NOVECTOR
#endif
IF (.NOT.LSYNCSTATS) CALL GSTATS(1950,0)
PNORM(1:KLEVXG)=SUM(PMFG(1:KLEVXG,:),DIM=2)
IF (.NOT.LDKINER) THEN
  PNORM(1:KLEVXG)=SQRT(PNORM(1:KLEVXG))
ENDIF

PAVE=SUM(PNORM(1:KLEVXG))
PAVE=PAVE/REAL(KLEVXG,JPRB)
IF (.NOT.LSYNCSTATS) CALL GSTATS(1950,1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPNORMAVE
