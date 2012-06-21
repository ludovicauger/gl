SUBROUTINE GPGEOTL(KPROMA,KSTART,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,&
                  &PALPH,PT5,PR5,PLNPR5,PALPH5)

!**** *GPGEOTL* - Computes half and full level geopotential,tangent linear

!     Purpose.
!     --------
!           Computes half and full level geopotential,tangent linear

!**   Interface.
!     ----------
!        *CALL* *GPGEOTL(KPROMA,KSTART,KPROF,KFLEV,PHI,PHIF,PT,PR,PLNPR,PALPH,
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
!        Modified 2000-11 by A. Untch: vertical finite element scheme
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
REAL_B :: ZPHI(KPROMA,KFLEV)
REAL_B :: ZOUT(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON


!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF AND FULL LEVEL GEOPOTENTIAL.
!              ------------------------------------------

IF(LVERTFE) THEN
! FULL LEVEL GEOPOTENTIAL
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      ZPHI(JLON,JLEV)=-PR (JLON,JLEV)*PT5(JLON,JLEV)&
       &*PLNPR5(JLON,JLEV)*VRDETAH(JLEV)&
                     &-PR5(JLON,JLEV)*PT (JLON,JLEV)&
       &*PLNPR5(JLON,JLEV)*VRDETAH(JLEV)&
                     &-PR5(JLON,JLEV)*PT5(JLON,JLEV)&
       &*PLNPR (JLON,JLEV)*VRDETAH(JLEV)
    ENDDO
  ENDDO
  CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZPHI,ZOUT,1)
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      PHIF(JLON,JLEV) =ZOUT(JLON,JLEV-1)
!  HALF LEVEL GEOPOTENTIAL
!!      IF(JLEV < KFLEV) PHI(JLON,JLEV)=PHIF(JLON,JLEV)&
!!       &+ZPHI(JLON,JLEV)*(VETAH(JLEV)-VETAF(JLEV))         
    ENDDO
  ENDDO
!  HALF LEVEL GEOPOTENTIAL
!!  DO JLON=KSTART,KPROF
!!    PHI(JLON,0)=_TWO_*PHIF(JLON,1)-PHI(JLON,1)
!!  ENDDO
  DO JLEV=KFLEV,1,-1
    DO JLON=KSTART,KPROF
      PHI(JLON,JLEV-1)=PHI(JLON,JLEV)&
       &+PR5(JLON,JLEV)*PT5(JLON,JLEV)*PLNPR(JLON,JLEV)&
       &+PR5(JLON,JLEV)*PT(JLON,JLEV)*PLNPR5(JLON,JLEV)&
       &+PR(JLON,JLEV)*PT5(JLON,JLEV)*PLNPR5(JLON,JLEV)
    ENDDO
  ENDDO
ELSE
!  HALF LEVEL GEOPOTENTIAL
  DO JLEV=KFLEV,1,-1
    DO JLON=KSTART,KPROF
      PHI(JLON,JLEV-1)=PHI(JLON,JLEV)&
       &+PR5(JLON,JLEV)*PT5(JLON,JLEV)*PLNPR(JLON,JLEV)&
       &+PR5(JLON,JLEV)*PT(JLON,JLEV)*PLNPR5(JLON,JLEV)&
       &+PR(JLON,JLEV)*PT5(JLON,JLEV)*PLNPR5(JLON,JLEV)
    ENDDO
  ENDDO
! FULL LEVEL GEOPOTENTIAL
  DO JLEV=1,KFLEV
    DO JLON=KSTART,KPROF
      PHIF(JLON,JLEV)=PHI(JLON,JLEV)&
       &+PALPH5(JLON,JLEV)*PR5(JLON,JLEV)*PT(JLON,JLEV)&
       &+PALPH5(JLON,JLEV)*PR(JLON,JLEV)*PT5(JLON,JLEV)&
       &+PALPH(JLON,JLEV)*PR5(JLON,JLEV)*PT5(JLON,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGEOTL




