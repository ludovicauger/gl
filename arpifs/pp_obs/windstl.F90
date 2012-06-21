
!     ******************************************************************

subroutine WINDStl(kN, pVelmin,pU, pV,pU5, pV5,pVEL5, pDIR5,pVEL, pDIR)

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU5(KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV5(KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEL5(KN) 
REAL(KIND=JPRB)                  :: PDIR5(KN) ! Argument NOT used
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

!     Variables with a 5 suffix are the corresponding trajectory
!     variables.

!**   METHOD

!     Winds less than a minimum wind speed of pVelmin are treated
!     as exactly zero.

!**   EXTERNALS

!     None.

!**   REFERENCES

!     None.

!     ------------------------------------------------------------------

!**   1. Convert to speed and direction.

IF (LHOOK) CALL DR_HOOK('WINDSTL',0,ZHOOK_HANDLE)
do j = 1, kN
  if (pVEL5(j)  >=  pVelmin) then
    pVEL(j) = (pU5(j)/pVEL5(j))*pU(j) + (pV5(j)/pVEL5(j))*pV(j)
!     d(atan(z))=1/(1+z**2) and z=(u/v)
    pDIR(j) = ((pV5(j)/pVEL5(j))*pU(j) -(pU5(j)/pVEL5(j))*pV(j))/pVEL5(j)
  else
    pVEL(j) = 0
    pDIR(j) = 0
  endif
ENDDO

IF (LHOOK) CALL DR_HOOK('WINDSTL',1,ZHOOK_HANDLE)
end

