FUNCTION rtlimb_erf(P_X)

!**** *rtlimb_erf* - Calculates the Gaussian error function.
!
!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the Gaussian error function 

!**   INTERFACE
!     ---------
!
!     rtlimb_erf(P_X) 
!     WHERE P_X      = Argument.
!     
!     rtlimb_erf is called from rtlimb_calc_pathcg, rtlimb_calc_pathcg_tl,
!                    rtlimb_calc_pathcg_ad, rtlimb_calc_pathcg_2d,
!                    rtlimb_calc_pathcg_2d_tl, rtlimb_calc_pathcg_2d_ad
!**   METHOD
!     ------
!     The error function from Abram+Stegun, page 299, 7.1.26.
 

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

Use yomhook   ,Only : lhook,   dr_hook

IMPLICIT NONE

REAL(KIND=JPRB) :: P_X,Z_T,Z_ERF1,Z_ERF
REAL(KIND=JPRB) :: rtlimb_erf

Real(Kind=jprb) :: zhook_handle

!=================================================
      
If (lhook) Call dr_hook('RTLIMB_ERF',0,zhook_handle)

IF (ABS(P_X) > 5.0_JPRB) THEN

  rtlimb_erf=SIGN(1.0_JPRB,P_X) 

ELSE

  IF (ABS(P_X) < 1.0E-10_JPRB) THEN   

    rtlimb_erf=0.0_JPRB   !     Z_ERF(0.0) = 0.0

  ELSE

    Z_T=1.0_JPRB/(1.0_JPRB+0.3275911_JPRB*ABS(P_X))

    Z_ERF1= &
     & 1.0_JPRB-Z_T*(0.254829592_JPRB+Z_T*(-0.284496736_JPRB+Z_T* &
     & (1.421413741_JPRB+Z_T*(-1.453152027_JPRB+Z_T*1.061405429_JPRB)))) &
     & *EXP(-(P_X*P_X))  

! correct sign.

    rtlimb_erf=SIGN(Z_ERF1,P_X)

  ENDIF 

ENDIF

If (lhook) Call dr_hook('RTLIMB_ERF',1,zhook_handle)

END FUNCTION rtlimb_erf
