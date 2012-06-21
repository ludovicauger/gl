SUBROUTINE SITNU(KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SITNU*   - Continuity equation for semi-implicit.

!     Purpose.
!     --------
!           Evaluate operators Tau and Nu in semi-implicit.

!**   Interface.
!     ----------
!        *CALL* *SITNU(KLEV,KLON,PD,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE
!        PT    : TEMPERATURE
!        PSP   : SURFACE PRESSURE
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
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
!        Original : 87-10-15
!        MPP group  95-10-01 Adapted for Message Passing
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RKAPPA
USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIDELP   ,SIRDEL   ,&
            &SITR     ,SIRPRN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNLON


REAL_B :: PD(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PT(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PSP(KNLON)
REAL_B :: ZSDIV(KNLON,0:NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDT, JLEV, JLON

!     ------------------------------------------------------------------

!*       1.    SUM DIVERGENCE AND COMPUTES TEMPERATURE.
!              ----------------------------------------

DO JLON=1,KNLON
  ZSDIV(JLON,0)=_ZERO_
ENDDO
DO JLEV=1,NFLEVG
  DO JLON=1,KNLON
    IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
    ZSDIV(JLON,JLEV)=ZSDIV(JLON,JLEV-1)+PD(IDT)*SIDELP(JLEV)
    PT(IDT)=RKAPPA*SITR*(SIRDEL(JLEV)*SILNPR(JLEV)*ZSDIV(JLON,&
     &JLEV-1)&
     &+SIALPH(JLEV)*PD(IDT))
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*       2.    COMPUTES SURFACE PRESSURE.
!              --------------------------

DO JLON=1,KNLON
  PSP(JLON)=ZSDIV(JLON,NFLEVG)*SIRPRN
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SITNU
