SUBROUTINE ESPNORMB(PX,KLEV,PS,PMET,KFLEV,KFLSUR)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2
USE YEMDIM   , ONLY : NSECPL

#ifdef DOC

!**** *ESPNORMB* - Compute norms in spectral space

!     Purpose.
!     --------
!        Compute the norm in spectral space

!**   Interface.
!     ----------
!        *CALL* *ESPNORMB(PX,KLEV,PS,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        KLEV              : level of computation                (input)
!        PS(NFLEV)         : norm of the field                   (output)
!        PMET(NSECPL)      : Metric                              (input)
!        KFLEV, KFLSUR     : first dimensioning of output and    (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!      Called by ESPNORMSM.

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
!                   97-02-15 simplified norms for ALADIN
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR
INTEGER_M :: KLEV


REAL_B :: PX(KFLSUR,NSPEC2)
REAL_B :: PS(KFLEV)
REAL_B :: PMET(NSECPL)
CHARACTER*8 CLINFO

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, JLEV, JSPEC


!     ------------------------------------------------------------------

!*       1.    Call ESPNORMBM.
!              --------------


!     ------------------------------------------------------------------

!*       2.    Computes norm.
!              --------------

DO JLEV=1,KLEV
  PS(JLEV)=_ZERO_
  DO JSPEC=1,NSPEC2
    I=1+(JSPEC-1)/4
    PS(JLEV)=PS(JLEV)+PX(JLEV,JSPEC)*PX(JLEV,JSPEC)*PMET(I)
  ENDDO
ENDDO


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPNORMB
