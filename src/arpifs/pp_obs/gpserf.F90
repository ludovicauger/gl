FUNCTION gpserf(P_X)

!**** *gpserf* - Calculates the Gaussian error function.
!
!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the Gaussian error function 

!**   INTERFACE
!     ---------
!
!     gpserf(P_X) 
!     WHERE P_X      = Argument.
!     
!     gpserf is called from gpscalc_alpha, gpscalc_alphatl and gpacalc_alphaad

!**   METHOD
!     ------
!     The error function from Abram+Stegun, page 299, 7.1.26.
 

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


IMPLICIT NONE

REAL(KIND=JPRB), INTENT(IN) :: P_X
REAL(KIND=JPRB) :: Z_T,Z_ERF1,Z_ERF
REAL(KIND=JPRB) :: gpserf
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPSERF',0,ZHOOK_HANDLE)
IF (ABS(P_X) > 5.0_JPRB) THEN

  gpserf=SIGN(1.0_JPRB,P_X) 

ELSE

  IF (ABS(P_X) < 1.0E-10_JPRB) THEN   

    gpserf=0.0_JPRB   !     Z_ERF(0.0) = 0.0

  ELSE

    Z_T=1.0_JPRB/(1.0_JPRB+0.3275911_JPRB*ABS(P_X))

    Z_ERF1= &
     & 1.0_JPRB-Z_T*(0.254829592_JPRB+Z_T*(-0.284496736_JPRB+Z_T* &
     & (1.421413741_JPRB+Z_T*(-1.453152027_JPRB+Z_T*1.061405429_JPRB)))) &
     & *EXP(-(P_X*P_X))  

! correct sign.

    gpserf=SIGN(Z_ERF1,P_X)

  ENDIF 

ENDIF

IF (LHOOK) CALL DR_HOOK('GPSERF',1,ZHOOK_HANDLE)

END FUNCTION gpserf
