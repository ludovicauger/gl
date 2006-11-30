!********************************************************
Subroutine rtlimb_calc_zg_tl(profile,    &
                      profile_tl, &
                      psurf,      &
                      psurf_tl,   &
                      zgsurf,     &
                      zgsurf_tl)
	   
  ! Description:
  ! TL of calculate the geopotential from profile info 
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0      Jan 2004  Original - N Bormann (based on Sean Healy's routine)
  !--------------------------------------------------------------

  Use rtlimb_const, Only :    &
        rog,                 &
        c_virtual,           &
        q_ppmv_to_mixratio

  Use rtlimb_types, Only :    &
        profile_Type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

  ! subroutine args. 
  Type(profile_Type), Intent(in)     :: profile    ! Profile
  Type(profile_Type), Intent(inout)  :: profile_tl ! Profile TL
  Real(Kind=jprb),    Intent(in)     :: psurf      ! "surface" pressure
  Real(Kind=jprb),    Intent(in)     :: psurf_tl
  Real(Kind=jprb),    Intent(in)     :: zgsurf     ! "surface" geopotential 
  Real(Kind=jprb),    Intent(in)     :: zgsurf_tl
		       
  ! local variables

  Integer(Kind=jpim) :: i,n,ibot
  Real(Kind=jprb)    :: Tav( profile%nlevels-1 )
  Real(Kind=jprb)    :: Qav( profile%nlevels-1 )
  Real(Kind=jprb)    :: Tvirt( profile%nlevels-1 )

  Real(Kind=jprb)    :: Tav_tl( profile%nlevels-1 )
  Real(Kind=jprb)    :: Qav_tl( profile%nlevels-1 )
  Real(Kind=jprb)    :: Tvirt_tl( profile%nlevels-1 )

  Real(Kind=jprb)    :: zhook_handle

  !================================================

  If (lhook) Call dr_hook('RTLIMB_CALC_ZG_TL',0,zhook_handle)

  profile_tl%zg = 0.0_jprb

  !-------------------------------------------------
  ! 1)  calculate the mean q values in layers (g/Kg)
  !-------------------------------------------------

  Do i = 1, profile%nlevels - 1
       
     Qav(i) = 0.5_jprb * (profile%q(i) + profile%q(i+1))  &
      &                   * q_ppmv_to_mixratio * 1000.0_jprb

  End Do

  !-------------------------------------------------
  ! 2)  calculate the mean layer T values and virtual temp.
  !-------------------------------------------------

  Do i = 1, profile%nlevels-1

     Tav(i) = 0.5_jprb*(profile%t(i) + profile%t(i+1))
 
     Tvirt(i) = Tav(i)*(1.0_jprb+C_virtual*Qav(i))

  End Do


  ! TL part:
  !=========
  !-------------------------------------------------
  ! TL.1)  calculate the mean q values in layers (g/Kg) 
  !-------------------------------------------------

  Do i = 1, profile%nlevels - 1
       
     Qav_tl(i) = 0.5_jprb * (profile_tl%q(i) + profile_tl%q(i+1)) &
      &                       * q_ppmv_to_mixratio * 1000.0_jprb

  End Do

  !-------------------------------------------------
  ! TL.2)  calculate the mean layer T values and virtual temp.  
  !-------------------------------------------------

  DO i = 1, profile%nlevels-1

    Tav_tl(i) = 0.5_jprb*(profile_tl%t(i) + profile_tl%t(i+1))
 
    Tvirt_tl(i) = Tav_tl(i)*(1.0_jprb+C_virtual*Qav(i)) + Tav(i)*C_virtual*Qav_tl(i)

  End Do

  !-------------------------------------------------
  ! TL.3)  search for lowest level
  !-------------------------------------------------

  ibot = profile%nlevels

  Do 
   
    If (profile%p( ibot ) <= psurf) Exit
    ibot = ibot-1

  End Do

  !-------------------------------------------------
  ! TL.4)  calculate geopotential 
  !-------------------------------------------------
   
  profile_tl%zg( ibot ) = zgsurf_tl                              &
         +  Rog*Tvirt_tl(ibot-1)*LOG(psurf/profile%p(ibot))    &
         +  Rog*Tvirt(ibot-1)*psurf_tl/psurf 
  
  Do i=ibot-1, 1, -1

     profile_tl%zg(i) = profile_tl%zg(i+1) &
        + Rog*Tvirt_tl(i)*LOG(profile%p(i+1)/profile%p(i))

  End Do

  If ( ibot < profile%nlevels ) Then
     Do i=ibot+1, profile%nlevels

        profile_tl%zg(i) = profile_tl%zg(i-1) &
          - Rog*Tvirt_tl(i-1)*LOG(profile%p(i)/profile%p(i-1))

     End Do
  End If

  If (lhook) Call dr_hook('RTLIMB_CALC_ZG_TL',1,zhook_handle)

 Return  
     
End Subroutine rtlimb_calc_zg_tl
