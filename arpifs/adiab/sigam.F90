SUBROUTINE SIGAM(KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SIGAM* - Solve hydrostatic operator in semi-implicit

!     Purpose.
!     --------
!           Operator gamma to compute p.

!**   Interface.
!     ----------
!        *CALL* *SIGAM(KLEV,KLON,PD,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE       (output)
!        PT    : TEMPERATURE      (input)
!        PSP   : SURFACE PRESSURE (input)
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified 95-10-01 Adapted for Message Passing
!        Modified 2000-05  Modifications for vertical finite elements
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

!     ------------------------------------------------------------------

!*       1.    SUM GEOPOTENTIAL, COMPUTES P AND PUT IT IN PD.
!              ----------------------------------------------
IF(LVERTFE) THEN
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZSPHI(JLON,JLEV)=-RD*PT(IDT)*SILNPR(JLEV)*VRDETAH(JLEV)
    ENDDO
  ENDDO
  CALL VERINT(KNLON,1,KNLON,NFLEVG,ZSPHI(1,1),ZOUT,1)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PD(IDT)=ZOUT(JLON,JLEV-1)+PSP(JLON)*SIRPRG
    ENDDO
  ENDDO
ELSE
  ZSPHI(:,NFLEVG)=_ZERO_

  DO JLEV=NFLEVG,1,-1
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZSPHI(JLON,JLEV-1)=ZSPHI(JLON,JLEV)+RD*PT(IDT)*SILNPR(JLEV)
      PD(IDT)=ZSPHI(JLON,JLEV)+SIALPH(JLEV)*RD*PT(IDT)+PSP(JLON)*SIRPRG
    ENDDO
  ENDDO
ENDIF

!      -----------------------------------------------------------------

RETURN
END SUBROUTINE SIGAM
