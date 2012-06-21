SUBROUTINE SITNUAD(KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SITNUAD*   - Continuity equation for semi-implicit.ADJOINT

!     Purpose.
!     --------
!           Evaluate operators Tau and Nu in semi-implicit.

!**   Interface.
!     ----------
!        *CALL* *SITNUA(KLEV,KLON,PD,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL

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
!        Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original :  89-12-12
!        P. Courtier 92-07-15 Optimisation
!        L. Isaksen  96-02-20 Adapted for Message Passing
!        E.Andersson 96-07-25 Fujitsu vectorisation
!        A. Untch    2000-12  Vertical finite element scheme
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RKAPPA
USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIDELP   ,SIRDEL   ,&
            &SITR     ,SIRPRN   ,SITLAF
USE YOMGEM   , ONLY : VRDETAH
USE YOMCVER  , ONLY : LVERTFE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNLON


REAL_B :: PD(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PT(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PSP(KNLON)
REAL_B :: ZSDIV(KNLON,0:NFLEVG), ZOUT(KNLON,0:NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDT, JLEV, JLON
REAL_B :: ZREC

!     ------------------------------------------------------------------

!*       2.    COMPUTES SURFACE PRESSURE.
!              --------------------------

DO JLON=1,KNLON
  IF(LVERTFE) THEN
    ZOUT(JLON,NFLEVG)=SIRPRN*PSP(JLON)
  ELSE
    ZSDIV(JLON,NFLEVG)=SIRPRN*PSP(JLON)
  ENDIF
  PSP(JLON)=_ZERO_
ENDDO
!     ------------------------------------------------------------------

!*       1.    SUM DIVERGENCE.
!              ---------------

IF(LVERTFE) THEN

  DO JLEV=1,NFLEVG
    ZREC=_ONE_/SITLAF(JLEV)
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZOUT(JLON,JLEV-1)=RKAPPA*SITR*PT(IDT)*ZREC
    ENDDO
  ENDDO
  CALL VERINTAD(KNLON,1,KNLON,NFLEVG,ZSDIV(1,1),ZOUT,0)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PD(IDT)=PD(IDT)+ZSDIV(JLON,JLEV)*SIDELP(JLEV)*VRDETAH(JLEV)
      PT(IDT)=_ZERO_
    ENDDO
  ENDDO

ELSE

  DO JLEV=NFLEVG,1,-1
!OCL NOVREC
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PD(IDT)=PD(IDT)+RKAPPA*SITR*SIALPH(JLEV)*PT(IDT)&
       &+SIDELP(JLEV)*ZSDIV(JLON,JLEV)
      ZSDIV(JLON,JLEV-1)=RKAPPA*SITR*&
       &SIRDEL(JLEV)*SILNPR(JLEV)*PT(IDT)&
       &+ZSDIV(JLON,JLEV)
      PT(IDT)=_ZERO_
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SITNUAD


