SUBROUTINE GPGEOAD(KPROMA,KSTART,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,&
                  &PALPH,PT5,PR5,PLNPR5,PALPH5)

!**** *GPGEOAD* - Computes half and full level geopotential,adjoint

!     Purpose.
!     --------
!           Computes half and full level geopotential, adjoint

!**   Interface.
!     ----------
!        *CALL* *GPGEOAD(KPROMA,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,PALPH,
!                       PT5,PR5,PLNPR5,PALPH5)

!        Explicit arguments :
!        --------------------
!           KPROMA : horiz. dimensioning
!           KSTART :  start of the packet
!           KPROF  : depth of work
!           KFLEV  : number of levels
!           PHI(KPROMA,0:KFLEV)   HALF LEVEL GEOPOTENTIAL    (output)
!           PHIF(KPROMA,KFLEV)    FULL LEVEL GEOPOTENTIAL    (output)
!           PT(KPROMA,KFLEV)     TEMPERATURE                 (input)
!           PR(KPROMA,KFLEV)      R                          ( input)
!           PLNPR(KPROMA,KFLEV)   LOG OF RATIO OF PRESSURE   (input)
!           PALPH(KPROMA,KFLEV)   HYDROSTATICS               (input)
!           PT5(KPROMA,KFLEV)     TEMPERATURE                (input-t)
!           PR5(KPROMA,KFLEV)      R                         (input-t)
!           PLNPR5(KPROMA,KFLEV)   LOG OF RATIO OF PRESSURE  (input-t)
!           PALPH5(KPROMA,KFLEV)   HYDROSTATICS              (input-t)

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
!        Jean-Noel Thepaut METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : 89-12-12
!        modification: 92-04-10 loop indexes
!        Modified 2000-12 by A. Untch: vertical finite element scheme
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMGEM   , ONLY : VETAH,    VETAF,   VRDETAH
USE YOMCVER  , ONLY : LVERTFE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B :: PHI(KPROMA,0:KFLEV)
REAL_B :: PHIF(KPROMA,KFLEV)
REAL_B :: PT(KPROMA,KFLEV)
REAL_B :: PR(KPROMA,KFLEV)
REAL_B :: PLNPR(KPROMA,KFLEV)
REAL_B :: PALPH(KPROMA,KFLEV)
!     ------------------------------------------------------------------
REAL_B :: PT5(KPROMA,KFLEV)
REAL_B :: PR5(KPROMA,KFLEV)
REAL_B :: PLNPR5(KPROMA,KFLEV)
REAL_B :: PALPH5(KPROMA,KFLEV)

!     LOCAL REAL ARRAYS
REAL_B :: ZPHI(KPROMA,KFLEV),ZPHI2(KPROMA,KFLEV)
REAL_B :: ZOUT(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON


!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF AND FULL LEVEL GEOPOTENTIAL.
!              ------------------------------------------

IF(LVERTFE) THEN
  ZPHI(KSTART:KPROF,0:KFLEV)=_ZERO_
!  HALF LEVEL GEOPOTENTIAL
!!  DO JLON=KSTART,KPROF
!!    PHI(JLON,1)=PHI(JLON,1)-PHI(JLON,0)
!!    PHIF(JLON,1)=_TWO_*PHI(JLON,0)
!!  ENDDO
!!  DO JLEV=1,KFLEV-1
!!    DO JLON=KSTART,KPROF
!!      ZPHI(JLON,JLEV)=PHI(JLON,JLEV)*(VETAH(JLEV)-VETAF(JLEV))
!!      PHIF(JLON,JLEV)=PHIF(JLON,JLEV)+PHI(JLON,JLEV)
!!      PHI(JLON,JLEV)=_ZERO_
!!    ENDDO
!!  ENDDO
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV)=PR(JLON,JLEV)+PLNPR5(JLON,JLEV)*&
       &PT5(JLON,JLEV)*PHI(JLON,JLEV-1)
      PT(JLON,JLEV)=PT(JLON,JLEV)+PLNPR5(JLON,JLEV)*&
       &PR5(JLON,JLEV)*PHI(JLON,JLEV-1)
      PLNPR(JLON,JLEV)=PLNPR(JLON,JLEV)+PR5(JLON,JLEV)*&
       &PT5(JLON,JLEV)*PHI(JLON,JLEV-1)
      PHI(JLON,JLEV)=PHI(JLON,JLEV)+PHI(JLON,JLEV-1)
      PHI(JLON,JLEV-1)=_ZERO_
    ENDDO
  ENDDO
!  FULL LEVEL GEOPOTENTIAL
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      ZOUT(JLON,JLEV-1)=PHIF(JLON,JLEV)
    ENDDO
  ENDDO
  ZOUT(KSTART:KPROF,KFLEV)=_ZERO_
  CALL VERINTAD(KPROMA,KSTART,KPROF,KFLEV,ZPHI2,ZOUT,1)
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      ZPHI(JLON,JLEV)=ZPHI(JLON,JLEV)+ZPHI2(JLON,JLEV)
      PLNPR (JLON,JLEV)=PLNPR (JLON,JLEV)&
       &-PR5(JLON,JLEV)*PT5(JLON,JLEV)*ZPHI(JLON,JLEV)*VRDETAH(JLEV)
      PT (JLON,JLEV)=PT (JLON,JLEV)&
       &-PR5(JLON,JLEV)*ZPHI(JLON,JLEV)*PLNPR5(JLON,JLEV)*VRDETAH(JLEV)
      PR (JLON,JLEV)=PR (JLON,JLEV)&
       &-ZPHI(JLON,JLEV)*PT5(JLON,JLEV)*PLNPR5(JLON,JLEV)*VRDETAH(JLEV)
      PHIF(JLON,JLEV)=_ZERO_
    ENDDO
  ENDDO
ELSE
!  FULL LEVEL GEOPOTENTIAL
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      PALPH(JLON,JLEV)=PALPH(JLON,JLEV)+PR5(JLON,JLEV)*&
       &PT5(JLON,JLEV)*PHIF(JLON,JLEV)
      PR(JLON,JLEV)=PR(JLON,JLEV)+PALPH5(JLON,JLEV)*&
       &PT5(JLON,JLEV)*PHIF(JLON,JLEV)
      PT(JLON,JLEV)=PT(JLON,JLEV)+PALPH5(JLON,JLEV)*&
       &PR5(JLON,JLEV)*PHIF(JLON,JLEV)
      PHI(JLON,JLEV)=PHI(JLON,JLEV)+PHIF(JLON,JLEV)
      PHIF(JLON,JLEV)=_ZERO_
    ENDDO
  ENDDO
!  HALF LEVEL GEOPOTENTIAL
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV)=PR(JLON,JLEV)+PLNPR5(JLON,JLEV)*&
       &PT5(JLON,JLEV)*PHI(JLON,JLEV-1)
      PT(JLON,JLEV)=PT(JLON,JLEV)+PLNPR5(JLON,JLEV)*&
       &PR5(JLON,JLEV)*PHI(JLON,JLEV-1)
      PLNPR(JLON,JLEV)=PLNPR(JLON,JLEV)+PR5(JLON,JLEV)*&
       &PT5(JLON,JLEV)*PHI(JLON,JLEV-1)
      PHI(JLON,JLEV)=PHI(JLON,JLEV)+PHI(JLON,JLEV- 1)
      PHI(JLON,JLEV-1)=_ZERO_
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGEOAD



