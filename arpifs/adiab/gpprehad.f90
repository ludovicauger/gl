SUBROUTINE GPPREHAD(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH)

!**** *GPPREHAD* - Computes half level pressure, adjoint

!     Purpose.
!     --------
!           Computes pressures at half model levels - adjoint.

!**   Interface.
!     ----------
!        *CALL* *GPPREHAD(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH)

!        Explicit arguments :
!        --------------------
!                              KPROMA    : DIMENSIONING
!                              KSTART    : START OF THE PACKET.
!                              KPROF     : DEPTH OF WORK
!                              KFLEV     : VERT. DIMENSIONING
!                              PRESH(KPROMA,0:KFLEV) - HALF LEVEL PRESSURE
!                              PVAH(KFLEV),PVBH(KFLEV)- VERTICAL COORDINATE

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation
!     Half level P:     PHk = Ak + Bk * Ps


!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD
!        Erik Andersson, Jean-Noel Thepaut

!     Modifications.
!     --------------
!        Original : 92-11-23
!     ------------------------------------------------------------------



#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



REAL_B :: PRESH(KPROMA,0:KFLEV)
REAL_B :: PVAH(0:KFLEV),PVBH(0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON


!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL PRESSURES.
!              ------------------------------


DO JLEV=0,KFLEV-1
  DO JLON=KSTART,KPROF
    PRESH(JLON,KFLEV)=PRESH(JLON,KFLEV)+PVBH(JLEV)*PRESH(JLON,JLEV)
    PRESH(JLON,JLEV)=_ZERO_
  ENDDO
ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPPREHAD


