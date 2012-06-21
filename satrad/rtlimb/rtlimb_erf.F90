!**************************************************************
      FUNCTION rtlimb_ERF(X)

      Use parkind1, Only : jpim,    jprb

      Use yomhook   ,Only : lhook,   dr_hook

      IMPLICIT none

      Real(Kind=jprb)  ::  rtlimb_ERF

      Real(Kind=jprb), INTENT(in)  :: x

      Real(Kind=jprb)  :: t

      Real(Kind=jprb) :: zhook_handle

      !=================================================

      If (lhook) Call dr_hook('RTLIMB_ERF',0,zhook_handle)

      IF (ABS(X).GT.9.0_jprb) GO TO 4
      
      IF (X == 0) THEN 
      
         rtlimb_ERF = 0.0_jprb
      
      ELSE IF (X > 0.0_jprb) THEN
      
         T=1.0_jprb/(1.0_jprb+0.47047_jprb*X)
         rtlimb_ERF=1.0_jprb-(0.3480242_jprb-(0.0958798_jprb-0.7478556_jprb*T)*T)*T*EXP(-(X*X))
	 
      ELSE   !(X < 0.0)!
      
        T=1.0_jprb/(1.0_jprb-0.47047_jprb*X)
        rtlimb_ERF=(0.3480242_jprb-(0.0958798_jprb-0.7478556_jprb*T)*T)*T*EXP(-(X*X))-1.0_jprb

      ENDIF   
      	 	 
      If (lhook) Call dr_hook('RTLIMB_ERF',1,zhook_handle)

      RETURN
    
 4    rtlimb_ERF=SIGN(1.0_jprb,X)
 
      If (lhook) Call dr_hook('RTLIMB_ERF',1,zhook_handle)

      RETURN
      END FUNCTION rtlimb_erf

