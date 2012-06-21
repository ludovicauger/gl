SUBROUTINE SIPTPAD(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!**** *SIPTPAD* - Counterpart of SITNUAD in nonhydrostatic adjoint

!     Purpose.
!     --------
!           Provide corrections of temperature, surface
!           pressure and nonhydrostatic perturbation from
!           3D divergence in semiimplicit

!**   Interface.
!     ----------
!        *CALL* *SIPTPAD(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PDH   : HORIZONTAL DIVERGENCE  - input
!        PDV   : VERTICAL   DIVERGENCE  - input
!        PRNH  : NONHYDROSTATIC PRESSURE DEPARTURE DEVIDED BY
!                REFERENCE PRESSURE     - output
!        PT    : TEMPERATURE            - output
!        PSP   : SURFACE PRESSURE       - output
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
!        Arpege/Aladin Documentation

!     Author.
!     -------
!        Martin Charron  CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : November 1998
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD
USE YOMDYN   , ONLY : SITR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNLON


REAL_B :: PDH (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PDV (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PRNH(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PT  (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: PSP (KNLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAD, ILEV, ILON, INLON, JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: Z3DIVC


!     ------------------------------------------------------------------

ILEV = KLEV
ILON = KLON
INLON= KNLON

Z3DIVC=_ZERO_

DO JLEV = NFLEVG,1,-1
  DO JLON = INLON,1,-1
    IAD = 1 + (JLEV-1)*ILEV + (JLON-1)*ILON

    Z3DIVC=Z3DIVC+RCPD*PRNH(IAD)
    PRNH(IAD)=-RCPD*PRNH(IAD)/(RD*SITR)
    Z3DIVC=Z3DIVC+RD*SITR*PT(IAD)
    PT(IAD)=_ZERO_
    PDH(IAD)=PDH(IAD)+_ONE_/RCVD*Z3DIVC
    PDV(IAD)=PDV(IAD)+_ONE_/RCVD*Z3DIVC
    Z3DIVC=_ZERO_
  ENDDO
ENDDO

CALL SITNUAD(ILEV,ILON,PDH,PRNH,PSP,INLON)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SIPTPAD
