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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!   INPUT:

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLATP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVER(KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCD(0:KLATP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAL(KLEV,8,0:KLATP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAA(0:KLATP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDV(2,KDIM2,0:KLATP) 
!   INPUT/OUTPUT:
REAL(KIND=JPRB) :: ZB(KLEV,4)
REAL(KIND=JPRB) :: ZD1(KLEV,0:KLATP),ZTT(2,KLEV,0:KLATP)

INTEGER(KIND=JPIM) :: JJ, JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "mvectr.intfb.h"

IF (LHOOK) CALL DR_HOOK('DIFIM0',0,ZHOOK_HANDLE)
DO JJ = 0, KLATP
  DO JK = 1, KLEV
    ZD1(JK,JJ)= PDV(1,JK,JJ) * PSCD(JJ)/PVER(JK)
  ENDDO
ENDDO
DO JK = 1, KLEV
  ZB(JK,4) = PAA(0)
  ZB(JK,2) = 1.0_JPRB/(PVER(JK)*PKD)
  ZB(JK,3) = -1.0_JPRB
  ZB(JK,1) = PAA(0)
ENDDO

CALL MVECTR(KLATP+1,KLEV,ZTT,ZB,PAL,PAA,ZD1)

DO JJ = 0, KLATP
  DO JK = 1, KLEV
    PDV(1,JK,JJ) = ZTT(2,JK,JJ)
  ENDDO
ENDDO

! -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DIFIM0',1,ZHOOK_HANDLE)
END SUBROUTINE DIFIM0

