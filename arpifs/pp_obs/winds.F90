
!     ******************************************************************

subroutine WINDS(kN, pVelmin,pU, pV,pVEL, pDIR)

!**** WINDS converts (u,v) to wind speed and direction

!     Ross Hoffman           ECMWF           91-08-09      IFS
!     SCCS keywords W, G: @(#)winds.for 1.3 1/16/92

!     PURPOSE

!     Calculates wind speed and direction from (u,v) components.

!**   INTERFACE

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVELMIN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVEL(KN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIR(KN) 
INTEGER(KIND=JPIM) :: j
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     kN        Number of data locations              (Input-Constant)
!     pVelmin   Minimum non-zero velocity magnitude   (Input-Constant)
!     pU        U-component wind (lowest layer)       (Input)
!     pV        V-component wind (lowest layer)       (Input)
!     pVEL      Wind speed                            (Output)
!     pDIR      Wind direction (rad)                  (Output)

!**   METHOD

!     Winds less than a minimum wind speed of pVelmin are treated
!     as exactly zero.

!**   EXTERNALS

!     None.

!**   REFERENCES

!     None.

!     ------------------------------------------------------------------

!**   1. Convert to speed and direction.

IF (LHOOK) CALL DR_HOOK('WINDS',0,ZHOOK_HANDLE)
do j = 1, kN
  pVEL(j) = sqrt(pU(j)**2 + pV(j)**2)
  if (pVEL(j)  >=  pVelmin) then
    pDIR(j) = atan2(-pU(j), -pV(j))
  else
    pVEL(j) = 0
    pDIR(j) = 0
  endif
ENDDO

IF (LHOOK) CALL DR_HOOK('WINDS',1,ZHOOK_HANDLE)
end

