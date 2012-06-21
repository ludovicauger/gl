SUBROUTINE GEO923(KPINT,KLEN,PBO,PLONG,PMU,PSLAC,PSLOC,PCLOC)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDLON
USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,GLOPO    ,FACDI
USE YOMCST   , ONLY : RPI
USE YOMLEG   , ONLY : RW       ,RMU
USE YOMGEM   , ONLY : NLOEN    ,NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET

#ifdef DOC
!**** *GEO923*

!     PURPOSE.
!     --------
!      Compute the constants (YOMDIL) and fields related to the geometry
!      which are used by configuration 923.

!     INTERFACE.
!     ----------
!      CALL GEO923(KPINT,PMU,PSLAC,PSLOC,PCLOC)
!          KPINT : size of interpolation box                        ( input)
!          KLEN  : real size of grid                                (output)
!          PBO   : sine of the boundary latitudes of the NDGLG boxes|
!          PLONG : cosine of latitude on the computation grid       |
!          PMU   : sine of latitude on the computation grid         | output
!          PSLAC : sine of the latitudes of the subgrid             | fields
!          PSLOC : sine of the longitudes of the subgrid            |
!          PCLOC : cosine of the longitudes of the subgrid          |

!     AUTHORS.
!     --------
!      D. Giard 97-03-13 from INCLIx

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEN
INTEGER_M :: KPINT



REAL_B :: PBO(NDGLG+1),PLONG(NDGLG)
REAL_B :: PMU(NDGLG*NDLON),PSLAC(NDGLG*KPINT)
REAL_B :: PSLOC(NDLON*KPINT,NDGLG),PCLOC(NDLON*KPINT,NDGLG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, IND, J, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZC1, ZC2, ZC3, ZCJ


!  YOMDIL

SLAPO = RMUCEN
GLAPO = SQRT(_ONE_-RMUCEN**2)
SLOPO = SIN(RLOCEN)
GLOPO = COS(RLOCEN)
FACDI = RSTRET
NPOTYP= NSTTYP

!  PBO = Sine of the boundary latitudes of the NDGLG boxes.

PBO(1) = _ONE_
DO JJ=1,NDGLG-1
  IND = MIN(JJ,NDGLG+1-JJ)
  PBO(JJ+1) = PBO(JJ) - _TWO_*RW(IND)
ENDDO
PBO(NDGLG+1) = -_ONE_

!  PLONG = Cosine of latitude on the computation grid.

DO JJ=1,NDGLG
  IND = MIN(JJ,NDGLG+1-JJ)
  PLONG(JJ) = SQRT(_ONE_-RMU(IND)**2)
ENDDO

!  PMU   = Sine of latitude on the computation grid.
!  PSLAC = Sine of the latitudes of the subgrid.
!  PSLOC = Sine of the longitudes of the subgrid.
!  PCLOC = Cosine of the longitudes of the subgrid.

ZC1 = _ONE_/REAL(KPINT,JPRB)
ZC2 = _TWO_*RPI*ZC1
ZC3 = _HALF_*REAL(1+KPINT,JPRB)
ILEN = 0
DO JJ=1,NDGLG
  ZCJ = ZC2/REAL(NLOEN(JJ),JPRB)
  DO J=1,NLOEN(JJ)
    PMU(J+ILEN) = RMU(JJ)
  ENDDO
  DO J=1,KPINT
    PSLAC((JJ-1)*KPINT+J) = PBO(JJ) + ZC1*(PBO(JJ+1)-PBO(JJ))*(J-_HALF_)
  ENDDO
  DO J=1,NLOEN(JJ)*KPINT
    PSLOC(J,JJ) = SIN( ZCJ*(J-ZC3) )
    PCLOC(J,JJ) = COS( ZCJ*(J-ZC3) )
  ENDDO
  ILEN = ILEN + NLOEN(JJ)
ENDDO
KLEN = ILEN

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GEO923
