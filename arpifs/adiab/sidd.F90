SUBROUTINE SIDD(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!**** * SIDD* - Provide 3D divergence increment in semi-implicit
!               scheme for the case of nonhydrostatic dynamics

!     Purpose.
!     --------
!           Operators gamma, h, L.

!**   Interface.
!     ----------
!        *CALL* *SIDD(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PDH   : HORIZONTAL DIVERGENCE  - output
!        PDV   : VERTICAL   DIVERGENCE  - output
!        PRNH  : NONHYDROSTATIC PRESSURE DEPARTURE DEVIDED BY
!                REFERENCE PRESSURE     - input
!        PT    : TEMPERATURE            - input
!        PSP   : SURFACE PRESSURE       - input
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
!        Radmila Bubnova  *GMAP/COMPAS - stage MRE*

!     Modifications.
!     --------------
!        Original : 93-03-24
!        L. Isaksen 96-05-05  Adapted for Message Passing
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RG       ,RD
USE YOMDYN   , ONLY : SITR, SITRA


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

REAL_B :: ZW3D(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL_B :: ZW2D(KNLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, ILON, INLON, JAD, JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZDIM

!     ------------------------------------------------------------------

!*       1.    SIGAM ON PT AND PSP: AS IN HYDROSTATIC.
!              ---------------------------------------

ILEV = KLEV
ILON = KLON
INLON= KNLON

CALL SIGAM(ILEV,ILON,PDH,PT,PSP,INLON)

!     ------------------------------------------------------------------

!*       2.    SIGAM ON PRNH, GAMMA APPLIED ONLY, FINISH PDH.
!              ----------------------------------------------

DO JLON = 1, INLON
  ZW2D(JLON)  = _ZERO_
ENDDO

CALL SIGAM(ILEV,ILON,ZW3D,PRNH,ZW2D,INLON)

DO JLEV = 1, NFLEVG
  DO JAD=1+(JLEV-1)*ILEV,1+(JLEV-1)*ILEV+(INLON-1)*ILON,ILON
    PDH(JAD) = PDH(JAD) - SITR*ZW3D(JAD) + RD*SITR*PRNH(JAD)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    SEVE ON PRNH, FINISH PDV.
!              --------------------------

CALL SEVE(ILEV,ILON,PRNH,ZW3D,INLON)

ZDIM = RG*RG/(RD*SITRA)
DO JLEV = 1, NFLEVG
  DO JAD=1+(JLEV-1)*ILEV,1+(JLEV-1)*ILEV+(INLON-1)*ILON,ILON
    PDV(JAD) = ZDIM*ZW3D(JAD)
  ENDDO
ENDDO

RETURN
END SUBROUTINE SIDD
