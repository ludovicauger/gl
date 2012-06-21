SUBROUTINE DIFIMI(KLTST,KLATMX,KLATP,KLEV,KDIM2,PVER,PSCD,PAL,PAA,PDV)

!  Implicit fourth-order horizontal diffusion for wavenumber KM#0

!     Explicit arguments :
!     --------------------
!      Input  
!      -----
!        KLTST - starting latitude of computations
!        KLATMX - first dimension of array
!        KLATP - length of computations in latitude
!        KLEV - vertical dimension
!        KDIM2 - second dimension of PDV
!        PVER - vertical dependency of K
!        PSCD - scaling factor
!        PAL  - precomputed array of coeffs for matrix inversion
!        PAA  - precomputed array of coeffs for matrix inversion

!      Input/output  
!      ------------
!        PDV - array to be processed


!   Author:
!   -------
!     M. Tolstykh, 04/1996

!   Modifications.
!   --------------
!    M.Hamrud   01/11/00 : trans package+remove pole point
!    M. Tolstykh, 11/2000 -  vertical dependency
!    J.Padilla Barbosa15/01/01:restore poles boundary condtns+bug corrections
!    M. Tolstykh 02/2002: Some optimizations
 

!   INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLATMX
INTEGER_M :: KLATP
INTEGER_M :: KLEV
INTEGER_M :: KLTST
INTEGER_M :: KDIM2

REAL_B,INTENT(IN) :: PAL(KLEV,8,0:KLATP)
REAL_B,INTENT(IN) :: PAA(0:KLATP)
REAL_B,INTENT(IN) :: PSCD(0:KLATP)
REAL_B,INTENT(IN) :: PVER(KLEV)
!   INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PDV(2,KDIM2,0:KLATMX)
!   LOCAL:
REAL_B :: ZD1(KLEV,0:KLATP),ZD2(KLEV,0:KLATP)
REAL_B :: ZB(KLEV,4)
REAL_B :: ZTT(2,KLEV,0:KLATP,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ, JK


DO JJ = 0, KLATP
  DO JK = 1, KLEV
    ZD1(JK,JJ) = PDV(1,JK,JJ+KLTST) * PSCD(JJ)/PVER(JK)
    ZD2(JK,JJ) = PDV(2,JK,JJ+KLTST) * PSCD(JJ)/PVER(JK)
  ENDDO
ENDDO
DO JK = 1, KLEV
  ZB(JK,1) = _ONE_
  ZB(JK,2) = _ZERO_
  ZB(JK,3) = _ZERO_
  ZB(JK,4) = _ONE_
ENDDO

CALL MVECTR(KLATP+1,KLEV,ZTT(1,1,0,1),ZB,PAL,PAA,ZD1)
CALL MVECTR(KLATP+1,KLEV,ZTT(1,1,0,2),ZB,PAL,PAA,ZD2)

DO JJ = 0, KLATP
  DO JK = 1, KLEV
    PDV(1,JK,JJ+KLTST) = ZTT(2,JK,JJ,1)
    PDV(2,JK,JJ+KLTST) = ZTT(2,JK,JJ,2)
  ENDDO
ENDDO

! -----------------------------------------------------------

RETURN
END SUBROUTINE DIFIMI



