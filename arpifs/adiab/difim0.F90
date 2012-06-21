SUBROUTINE DIFIM0(KLATP,KLEV,KDIM2,PKD,PVER,PSCD,PAL,PAA,PDV)

!  Implicit fourth-order horizontal diffusion for wavenumber KM=0

!     Explicit arguments :
!     --------------------
!      Input  
!      -----
!        KLATP = KDGL+1
!        KLEV - vertical dimension
!        KDIM2 - second dimension of PDV
!        PKD  - diffusion coefficient 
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
INTEGER_M :: KLATP
INTEGER_M :: KLEV
INTEGER_M :: KDIM2

REAL_B,INTENT(IN) :: PAL(KLEV,8,0:KLATP)
REAL_B,INTENT(IN) :: PAA(0:KLATP)
REAL_B,INTENT(IN) :: PSCD(0:KLATP)
REAL_B,INTENT(IN) :: PVER(KLEV)
REAL_B :: PKD
!   INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PDV(2,KDIM2,0:KLATP)
!   LOCAL:
REAL_B :: ZB(KLEV,4)
REAL_B :: ZD1(KLEV,0:KLATP),ZTT(2,KLEV,0:KLATP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ, JK


DO JJ = 0, KLATP
  DO JK = 1, KLEV
    ZD1(JK,JJ)= PDV(1,JK,JJ) * PSCD(JJ)/PVER(JK)
  ENDDO
ENDDO
DO JK = 1, KLEV
  ZB(JK,4) = PAA(0)
  ZB(JK,2) = _ONE_/(PVER(JK)*PKD)
  ZB(JK,3) = -_ONE_
  ZB(JK,1) = PAA(0)
ENDDO

CALL MVECTR(KLATP+1,KLEV,ZTT,ZB,PAL,PAA,ZD1)

DO JJ = 0, KLATP
  DO JK = 1, KLEV
    PDV(1,JK,JJ) = ZTT(2,JK,JJ)
  ENDDO
ENDDO

! -----------------------------------------------------------

RETURN
END SUBROUTINE DIFIM0



