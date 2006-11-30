SUBROUTINE rtlimb_erf_ad(X,X_HAT,ERF_HAT)

!**** *rtlimb_erf_ad* - Adjoint of the error function calculation 
!
!     S. Healy             ECMWF          2004/10/26
!
!     PURPOSE
!     -------
!     Adjoint of the error function calculation :

!**   INTERFACE
!     ---------
!
!    CALL rtlimb_erf_ad(...)  
!
!     
!     rtlimb_erf_ad is called from rtlimb_calc_pathcg_2d_ad

!**   METHOD
!     ------
!    
!     1) Abrmowitz and Stegun, Page 299, 7.1.25


!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/01/05 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

  Use yomhook   ,Only : lhook,   dr_hook

IMPLICIT NONE

REAL(KIND=JPRB), INTENT(IN)     :: X
REAL(KIND=JPRB), INTENT(INOUT)  :: X_HAT
REAL(KIND=JPRB), INTENT(INOUT)  :: ERF_HAT
REAL(KIND=JPRB) :: T,T_HAT 

Real(Kind=jprb)    :: zhook_handle

!-------------------------------------------------

If (lhook) Call dr_hook('RTLIMB_ERF_AD',0,zhook_handle)

T_HAT = 0.0_JPRB
      
IF (ABS(X) < 9.0_JPRB) THEN
      
   IF (X == 0.0_JPRB) THEN 
      
       ERF_HAT = 0.0_JPRB
                   
   ELSE IF (X > 0.0_JPRB) THEN
      
      T=1.0_JPRB/(1.0_JPRB+0.47047_JPRB*X)
    	
      T_HAT = T_HAT - &
      (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*T)*T)*EXP(-(X*X))*ERF_HAT
      X_HAT = X_HAT + &
      (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*T)*T)*T*EXP(-(X*X))* &
      2.0_JPRB*X*ERF_HAT
      ERF_HAT = 0.0_JPRB
      
      X_HAT = X_HAT - T/(1.0_JPRB+0.47047_JPRB*X)*0.47047_JPRB*T_HAT
      T_HAT = 0.0_JPRB       		
	 
   ELSE   !(X < 0.0)!
      
      T=1.0_JPRB/(1.0_JPRB-0.47047_JPRB*X)
     
      T_HAT = T_HAT + &
      (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*T)*T)*EXP(-(X*X))*ERF_HAT
      X_HAT = X_HAT - &
      (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*T)*T)*T*EXP(-(X*X))*&
      2.0_JPRB*X*ERF_HAT
      ERF_HAT = 0.0_JPRB
      
      X_HAT = X_HAT + T/(1.0_JPRB-0.47047_JPRB*X)*0.47047_JPRB*T_HAT
      T_HAT = 0.0_JPRB

   ENDIF   
      	 	 
ELSE
  
   ERF_HAT = 0.0_JPRB
         
ENDIF 

      
If (lhook) Call dr_hook('RTLIMB_ERF_AD',1,zhook_handle)

RETURN

      
END SUBROUTINE rtlimb_erf_ad
