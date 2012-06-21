SUBROUTINE SIGAMAD(KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SIGAMAD* - Solve hydrostatic operator in semi-implicit,ADJOINT

!     Purpose.
!     --------
!           Operator gamma to compute p.

!**   Interface.
!     ----------
!        *CALL* *SIGAMAD(KLEV,KLON,PD,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE       (input/output)
!        PT    : TEMPERATURE      (input/output)
!        PSP   : SURFACE PRESSURE (input/output)
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : 89-12-12
!        Modified 95-10-01 Adapted for Message Passing
!     E.Andersson 96-07-10 Fujitsu vectorisation
!     A. Untch    2000-12  Vertical finite element scheme
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RD
USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIRPRG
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
REAL_B :: ZSPHI(KNLON,0:NFLEVG), ZOUT(KNLON,0:NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDT, JLEV, JLON

!      -----------------------------------------------------------

!*       1.    SUM GEOPOTENTIAL, COMPUTES P AND PUT IT IN PD.
!              ----------------------------------------------

IF(LVERTFE) THEN
  ZOUT(:,:)=_ZERO_
  DO JLEV=1,NFLEVG
!OCL NOVREC
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PSP(JLON)=PSP(JLON)+SIRPRG*PD(IDT)
      ZOUT(JLON,JLEV-1)=PD(IDT)
      PD(IDT)=_ZERO_
    ENDDO
  ENDDO
  CALL VERINTAD(KNLON,1,KNLON,NFLEVG,ZSPHI(1,1),ZOUT,1)
  DO JLEV=1,NFLEVG
!OCL NOVREC
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PT(IDT)=PT(IDT)-RD*ZSPHI(JLON,JLEV)*SILNPR(JLEV)*VRDETAH(JLEV)
    ENDDO
  ENDDO

ELSE

  ZSPHI(:,0)=_ZERO_

  DO JLEV=1,NFLEVG
!OCL NOVREC
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PSP(JLON)=PSP(JLON)+SIRPRG*PD(IDT)
      PT(IDT)=PT(IDT)+RD*SIALPH(JLEV)*PD(IDT)&
       &+RD*SILNPR(JLEV)*ZSPHI(JLON,JLEV-1)
      ZSPHI(JLON,JLEV)=PD(IDT)+ZSPHI(JLON,JLEV-1)
      PD(IDT)=_ZERO_
    ENDDO
  ENDDO
ENDIF

!      -----------------------------------------------------------

RETURN
END SUBROUTINE SIGAMAD
