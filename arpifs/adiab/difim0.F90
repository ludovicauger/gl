SUBROUTINE DIFIM0(KLATP,KLEV,PKD,PVER,PSCD,PAL,PDV)

!  Implicit fourth-order horizontal diffusion for wavenumber KM=0

!     Explicit arguments :
!     --------------------
!      Input  
!      -----
!        KLATP = NDGL+1
!        KLEV - vertical dimension
!        PKD  - min. diffusion coefficient (Kd_min)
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
INTEGER_M :: KLATP
INTEGER_M :: KLEV

REAL_B :: PAL(9,0:KLATP)
REAL_B :: PSCD(0:KLATP)
REAL_B :: PVER(KLEV)
REAL_B :: PKD
!   INPUT/OUTPUT:
REAL_B :: PDV(0:KLATP,2,KLEV)
!   LOCAL:
REAL_B :: ZB(KLEV,4)
REAL_B :: ZD1(KLEV,0:KLATP),ZTT(2,KLEV,0:KLATP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ, JK


DO JK = 1, KLEV
  DO JJ = 0, KLATP
    ZD1(JK,JJ)= PDV(JJ,1,JK) * PSCD(JJ)/PVER(JK)
  ENDDO
  ZB(JK,4) = PAL(5,0)
  ZB(JK,2) = _ONE_/PKD
  ZB(JK,3) = -_ONE_
  ZB(JK,1) = PAL(5,0)
ENDDO

CALL MVECTR(KLATP+1,KLEV,ZTT,ZB,PAL,ZD1)

DO JK = 1, KLEV
  DO JJ = 0, KLATP
    PDV(JJ,1,JK) = ZTT(2,JK,JJ)*PVER(JK)
  ENDDO
ENDDO

! -----------------------------------------------------------

RETURN
END SUBROUTINE DIFIM0



