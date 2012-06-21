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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
 
!   INPUT:

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLATMX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLATP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLTST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVER(KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCD(0:KLATP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAL(KLEV,8,0:KLATP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAA(0:KLATP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDV(2,KDIM2,0:KLATMX) 
!   INPUT/OUTPUT:
REAL(KIND=JPRB) :: ZD1(KLEV,0:KLATP),ZD2(KLEV,0:KLATP)
REAL(KIND=JPRB) :: ZB(KLEV,4)
REAL(KIND=JPRB) :: ZTT(2,KLEV,0:KLATP,2)

INTEGER(KIND=JPIM) :: JJ, JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "mvectr.intfb.h"

IF (LHOOK) CALL DR_HOOK('DIFIMI',0,ZHOOK_HANDLE)
DO JJ = 0, KLATP
  DO JK = 1, KLEV
    ZD1(JK,JJ) = PDV(1,JK,JJ+KLTST) * PSCD(JJ)/PVER(JK)
    ZD2(JK,JJ) = PDV(2,JK,JJ+KLTST) * PSCD(JJ)/PVER(JK)
  ENDDO
ENDDO
DO JK = 1, KLEV
  ZB(JK,1) = 1.0_JPRB
  ZB(JK,2) = 0.0_JPRB
  ZB(JK,3) = 0.0_JPRB
  ZB(JK,4) = 1.0_JPRB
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

IF (LHOOK) CALL DR_HOOK('DIFIMI',1,ZHOOK_HANDLE)
END SUBROUTINE DIFIMI

