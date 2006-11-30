SUBROUTINE rtlimb_erf_tl(X,X_PRIME,ERF_PRIME)

!**** *rtlimb_erf_tl* - TL of error function
!
!     S. Healy             ECMWF          2004/10/26
!
!     PURPOSE
!     -------
!     Tangent linear of the error function calculation :

!**   INTERFACE
!     ---------
!
!    CALL rtlimb_erf_tl(X,X_PRIME,ERF_PRIME)  
!
!     
!     rtlimb_erf_tl is called from rtlimb_calc_pathcg_tl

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

REAL(KIND=JPRB), INTENT(IN)  :: X
REAL(KIND=JPRB), INTENT(IN)  :: X_PRIME
REAL(KIND=JPRB), INTENT(OUT) :: ERF_PRIME
REAL(KIND=JPRB) :: T,T_PRIME
Real(Kind=jprb) :: zhook_handle

!=================================================
      
If (lhook) Call dr_hook('RTLIMB_ERF_TL',0,zhook_handle)

IF (ABS(X) < 9.0_JPRB) THEN
      
   IF (X == 0_JPRB) THEN 
      
       ERF_PRIME = 0.0_JPRB
      
   ELSE IF (X > 0.0_JPRB) THEN
      
      T=1.0_JPRB/(1.0_JPRB+0.47047_JPRB*X)
    
      T_PRIME = -T/(1.0_JPRB+0.47047_JPRB*X)*0.47047_JPRB*X_PRIME
      
            
      ERF_PRIME=&
      -(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*T)*T)*EXP(-(X*X))*T_PRIME + &
       (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*T)*T)*T*EXP(-(X*X))* &
       2.0_JPRB*X*X_PRIME
	
	 
   ELSE   !(X < 0.0)!
      
      T=1.0_JPRB/(1.0_JPRB-0.47047_JPRB*X)
     
      T_PRIME = T/(1.0_JPRB-0.47047_JPRB*X)*0.47047_JPRB*X_PRIME
     
      ERF_PRIME = &
      (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*T)*T)*EXP(-(X*X))*T_PRIME - &
      (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*T)*T)*T*EXP(-(X*X))* &
      2.0_JPRB*X*X_PRIME

   ENDIF   
      	 	 
ELSE
  
   ERF_PRIME = 0.0_JPRB
         
ENDIF 

      
If (lhook) Call dr_hook('RTLIMB_ERF_TL',1,zhook_handle)

RETURN


END SUBROUTINE rtlimb_erf_tl
