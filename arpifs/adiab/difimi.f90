SUBROUTINE DIFIMI(KLTST,KLATMX,KLATP,KLEV,PVER,PSCD,PAL,PDV)

!  Implicit fourth-order horizontal diffusion for wavenumber KM#0

!     Explicit arguments :
!     --------------------
!      Input  
!      -----
!        KLTST - starting latitude of computations
!        KLATMX - first dimension of array
!        KLATP - length of computations in latitude
!        KLEV - vertical dimension
!        PVER - vertical dependency of Kd * ratio of Kd/Kd_min for given field
!        PSCD - scaling factor
!        PAL  - precomputed array for matrix inversion

!      Input/output  
!      ------------
!        PDV - array to be processed


!   Author:
!   -------
!     M. Tolstykh, 04/1996

!   INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLATMX
INTEGER_M :: KLATP
INTEGER_M :: KLEV
INTEGER_M :: KLTST

REAL_B :: PAL(9,0:KLATP)
REAL_B :: PSCD(0:KLATP)
REAL_B :: PVER(KLEV)
!   INPUT/OUTPUT:
REAL_B :: PDV(0:KLATMX,2,KLEV)
!   LOCAL:
REAL_B :: ZD1(KLEV,0:KLATP),ZD2(KLEV,0:KLATP)
REAL_B :: ZB(KLEV,4)
REAL_B :: ZTT(2,KLEV,0:KLATP,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ, JK


DO JK = 1, KLEV
  DO JJ = 0, KLATP
    ZD1(JK,JJ) = PDV(JJ+KLTST,1,JK) * PSCD(JJ)/PVER(JK)
    ZD2(JK,JJ) = PDV(JJ+KLTST,2,JK) * PSCD(JJ)/PVER(JK)
  ENDDO
  ZB(JK,1) = _ONE_
  ZB(JK,2) = _ZERO_
  ZB(JK,3) = _ZERO_
  ZB(JK,4) = _ONE_
ENDDO

CALL MVECTR(KLATP+1,KLEV,ZTT(1,1,0,1),ZB,PAL,ZD1)
CALL MVECTR(KLATP+1,KLEV,ZTT(1,1,0,2),ZB,PAL,ZD2)

DO JK = 1, KLEV
  DO JJ = 0, KLATP
    PDV(JJ+KLTST,1,JK) = ZTT(2,JK,JJ,1)*PVER(JK)
    PDV(JJ+KLTST,2,JK) = ZTT(2,JK,JJ,2)*PVER(JK)
  ENDDO
ENDDO

! -----------------------------------------------------------

RETURN
END SUBROUTINE DIFIMI



