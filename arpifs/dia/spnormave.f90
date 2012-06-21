SUBROUTINE SPNORMAVE(PMFG,KDIM1,KLEVXG,LDKINER,PNORM,PAVE)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX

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
!        PMFG(KLEVXG,0:NSMAX) : spectrum for each n             (input)
!        KLEVXG               : First dimension of output and   (input)
!                               input arrays.
!        LDKINER              : true if kinetic energy calc.    (input)
!        PNORM(KLEVXG)        : Average norm for each level     (output)
!        PAVE                 : Average norm                    (output)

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM1
INTEGER_M :: KLEVXG

!     DUMMY LOGICAL SCALARS
LOGICAL LDKINER

!     DUMMY REAL SCALARS
REAL_B :: PAVE


REAL_B :: PMFG(KDIM1,0:NSMAX)
REAL_B :: PNORM(KDIM1)

!     ------------------------------------------------------------------

!*       1.    Computes norm.
!              --------------

PNORM(1:KLEVXG)=SUM(PMFG(1:KLEVXG,:),DIM=2)
IF (.NOT.LDKINER) PNORM(1:KLEVXG)=SQRT(PNORM(1:KLEVXG))

PAVE=SUM(PNORM(1:KLEVXG))
PAVE=PAVE/REAL(KLEVXG,JPRB)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPNORMAVE
