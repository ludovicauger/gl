SUBROUTINE ESPNORMBE(PX,PY,PSK,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NSPEC2
USE YEMDIM   , ONLY : NSECPL

#ifdef DOC

!**** *ESPNORMBE* - Compute norms in spectral space, multitasking interface

!     Purpose.
!     --------
!        Compute the norm in spectral space, used for KE

!**   Interface.
!     ----------
!        *CALL* *ESPNORMBE(PX,PY,PSK,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        PY(KFLSUR,NSPEC2) : Input array                         (input)
!        PSK(NFLEV,0:NSMAX): spectrum at constant m              (output)
!        KLEV              : level of computation                (input)
!        PS(KFLEV)         : norm of the field                   (output)
!        PAVE              : Average over the levels             (output)
!        PMET(NSECPL)      : Metric                              (input)
!        KFLEV, KFLSUR     : first dimensioning of output and    (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls ESPNORMBM.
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
!                   98-06-26 P.Neytchev  Updating call of ESPNORMB
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR
INTEGER_M :: KLEV

!     DUMMY REAL SCALARS
REAL_B :: PAVE


REAL_B :: PX(KFLSUR,NSPEC2)
REAL_B :: PY(KFLSUR,NSPEC2)
REAL_B :: PSK(KFLEV,NSMAX)
REAL_B :: ZSN(KFLEV,NSMAX)
REAL_B :: PS(KFLEV)
REAL_B :: PMET(NSECPL)
CHARACTER*8 CLINFO

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, KK


!     ------------------------------------------------------------------

!*       1.    Call ESPNORMBM.
!              --------------


!     CALL ESPNORMB(PX,PSK,KLEV,PMET,KFLEV,KFLSUR)
CALL ESPNORMB(PX,KLEV,PSK,PMET,KFLEV,KFLSUR)

!     CALL ESPNORMB(PY,ZSN,KLEV,PMET,KFLEV,KFLSUR)
CALL ESPNORMB(PY,KLEV,ZSN,PMET,KFLEV,KFLSUR)

DO JLEV=1,KLEV
  DO KK=1,NSMAX
    PSK(JLEV,KK)=(PSK(JLEV,KK)+ZSN(JLEV,KK))*_HALF_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2.    Computes norm.
!              --------------

DO JLEV=1,KLEV
  PS(JLEV)=_ZERO_
  DO KK=NSMAX,1,-1
    PS(JLEV)=PS(JLEV)+PSK(JLEV,KK)
  ENDDO
  PS(JLEV)=PS(JLEV)/(NSMAX)
ENDDO

PAVE=_ZERO_
DO JLEV=1,KLEV
  PAVE=PAVE+PS(JLEV)
ENDDO
PAVE=PAVE/REAL(KLEV,JPRB)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPNORMBE
