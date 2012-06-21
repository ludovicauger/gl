SUBROUTINE GPGEO(KPROMA,KSTART,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,PALPH)

!**** *GPGEO* - Computes half and full level geopotential.

!     Purpose.
!     --------
!           Computes half and full level geopotential.

!**   Interface.
!     ----------
!        *CALL* *GPGEO(...)

!        Explicit arguments :
!        --------------------
!           KPROMA : horiz. dimensioning
!           KSTART :  start of work
!           KPROF  : depth of work
!           KFLEV  : number of levels
!           PHI (KPROMA,0:KFLEV)  HALF LEVEL GEOPOTENTIAL  (output)
!           PHIF(KPROMA,KFLEV)    FULL LEVEL GEOPOTENTIAL  (output)
!           PT  (KPROMA,KFLEV)    TEMPERATURE              (input)
!           PR  (KPROMA,KFLEV)    R                        (input)
!           PLNPR(KPROMA,KFLEV)   LOG OF RATIO OF PRESSURE (input)
!           PALPH(KPROMA,KFLEV)   HYDROSTATICS             (input)

!        Implicit arguments :    None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

REAL_B :: PHI  (KPROMA,0:KFLEV),PHIF (KPROMA,KFLEV)
REAL_B :: PT   (KPROMA,  KFLEV),PR   (KPROMA,KFLEV)
REAL_B :: PLNPR(KPROMA,  KFLEV),PALPH(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON


!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF AND FULL LEVEL GEOPOTENTIAL.
!              ------------------------------------------


DO JLEV=KFLEV,1,-1
  DO JLON=KSTART,KPROF
    PHI(JLON,JLEV-1)=PHI(JLON,JLEV)&
     &+PR(JLON,JLEV)*PT(JLON,JLEV)*PLNPR(JLON,JLEV)

    PHIF(JLON,JLEV) =PHI(JLON,JLEV)&
     &+PALPH(JLON,JLEV)*PR(JLON,JLEV)*PT(JLON,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGEO



