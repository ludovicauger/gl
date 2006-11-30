!********************************************************
Subroutine rtlimb_calc_zg_ad(profile,    &
                      profile_ad, &
                      psurf,      &
                      psurf_ad,   &
                      zgsurf,     &
                      zgsurf_ad)
	   
  ! Description:
  ! AD of calculate the geopotential from profile info 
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
  Type(profile_Type), Intent(inout)  :: profile_ad ! Profile TL
  Real(Kind=jprb),    Intent(in)     :: psurf      ! "surface" pressure
  Real(Kind=jprb),    Intent(inout)  :: psurf_ad
  Real(Kind=jprb),    Intent(in)     :: zgsurf     ! "surface" geopotential 
  Real(Kind=jprb),    Intent(inout)  :: zgsurf_ad
		       
  ! local variables

  Integer(Kind=jpim) :: i,n,ibot
  Real(Kind=jprb)    :: Tav( profile%nlevels-1 )
  Real(Kind=jprb)    :: Qav( profile%nlevels-1 )
  Real(Kind=jprb)    :: Tvirt( profile%nlevels-1 )

  Real(Kind=jprb)    :: Tav_ad( profile%nlevels-1 )
  Real(Kind=jprb)    :: Qav_ad( profile%nlevels-1 )
  Real(Kind=jprb)    :: Tvirt_ad( profile%nlevels-1 )

  Real(Kind=jprb)    :: zhook_handle

  !================================================

  If (lhook) Call dr_hook('RTLIMB_CALC_ZG_AD',0,zhook_handle)

  !-------------------------------------------------
  ! 1)  calculate the mean q values in layers (g/Kg)
  !-------------------------------------------------

  Do i = 1, profile%nlevels - 1
       
     Qav(i) = 0.5_jprb * (profile%q(i) + profile%q(i+1))  &
      &                  *q_ppmv_to_mixratio * 1000.0_jprb
 
  End Do

  !-------------------------------------------------
  ! 2)  calculate the mean layer T values and virtual temp.
  !-------------------------------------------------

  Do i = 1, profile%nlevels-1

   Tav(i) = 0.5_jprb*(profile%t(i) + profile%t(i+1))
 
   Tvirt(i) = Tav(i)*(1.0_jprb+C_virtual*Qav(i))

  End Do

  ! AD part:
  !========= 
  !
  !-------------------------------------------------
  ! Initialise local variables
  !-------------------------------------------------

  Tvirt_ad(:) = 0.0_jprb
  Qav_ad(:) = 0.0_jprb
  Tav_ad(:) = 0.0_jprb

  !-------------------------------------------------
  ! AD.3)  search for lowest level
  !-------------------------------------------------

  ibot = profile%nlevels

  Do 
   
     If (profile%p( ibot ) <= psurf) Exit
     ibot = ibot-1

  End Do

  !-------------------------------------------------
  ! AD.4)  calculate geopotential 
  !-------------------------------------------------
  
  If ( ibot < profile%nlevels ) Then
     Do i = profile%nlevels, ibot+1, -1

        Tvirt_ad(i-1) = Tvirt_ad(i-1) + Rog*LOG(profile%p(i)/profile%p(i-1))  &
         &                                      * profile_ad%zg(i)
        profile_ad%zg(i-1) = profile_ad%zg(i-1) + profile_ad%zg(i)

     End Do
  End If

  Do i = 1, ibot-1

     Tvirt_ad(i) = Tvirt_ad(i) + Rog*LOG(profile%p(i+1)/profile%p(i))  &
      &                                      * profile_ad%zg(i)
     profile_ad%zg(i+1) = profile_ad%zg(i+1) + profile_ad%zg(i)

  End Do

  psurf_ad  = psurf_ad + Rog * Tvirt(ibot-1) / psurf    * profile_ad%zg( ibot )
  zgsurf_ad = zgsurf_ad +                                 profile_ad%zg( ibot ) 
  Tvirt_ad(ibot-1) = Tvirt_ad(ibot-1)    &
    &                + Rog * LOG(psurf/profile%p(ibot)) * profile_ad%zg( ibot )
  
  !-------------------------------------------------
  ! AD.2)  calculate the mean layer T values and virtual temp.
  !-------------------------------------------------

  Do i = profile%nlevels-1, 1, -1

     Tav_ad(i) = Tav_ad(i) + (1.0_jprb+C_virtual*Qav(i))   * Tvirt_ad(i)
     Qav_ad(i) = Qav_ad(i) + Tav(i)*C_virtual         * Tvirt_ad(i)

     profile_ad%t(i)   = profile_ad%t(i)   + 0.5_jprb * Tav_ad(i)
     profile_ad%t(i+1) = profile_ad%t(i+1) + 0.5_jprb * Tav_ad(i) 

  End Do

  !-------------------------------------------------
  ! AD.1)  calculate the mean q values in layers (g/Kg)
  !-------------------------------------------------

  Do i = profile%nlevels - 1, 1, -1
   
     profile_ad%q(i)   = profile_ad%q(i)   &
      &   + 0.5_jprb*q_ppmv_to_mixratio * 1000.0_jprb * Qav_ad(i) 
     profile_ad%q(i+1) = profile_ad%q(i+1) &
      &   + 0.5_jprb*q_ppmv_to_mixratio * 1000.0_jprb * Qav_ad(i) 

  End Do

  If (lhook) Call dr_hook('RTLIMB_CALC_ZG_AD',1,zhook_handle)

  Return
       
End Subroutine rtlimb_calc_zg_ad
