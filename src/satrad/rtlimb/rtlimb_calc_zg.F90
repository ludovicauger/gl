!********************************************************
Subroutine rtlimb_calc_zg(profile,   &
                   psurf,     &
                   zgsurf)
	   
  ! Description:
  ! calculate the geopotential from profile info
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0      Jan 2004  Original - Niels Bormann (based on Sean Healy's routine)
  !--------------------------------------------------------------

  Use rtlimb_const, Only :    &
        rog,                  &
        c_virtual,            &
        q_ppmv_to_mixratio

  Use rtlimb_types, Only :    &
        profile_Type

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

  ! subroutine args. 
  Type(profile_Type), Intent(inout)  :: profile
  Real(Kind=jprb),    Intent(in)     :: psurf
  Real(Kind=jprb),    Intent(in)     :: zgsurf
		       
  ! local variables

  Integer(Kind=jpim) :: i,n,ibot
  Real(Kind=jprb)    :: Tav( profile%nlevels-1 )
  Real(Kind=jprb)    :: Qav( profile%nlevels-1 )
  Real(Kind=jprb)    :: Tvirt( profile%nlevels-1 )

  Real(Kind=jprb) :: zhook_handle

  !================================================

  If (lhook) Call dr_hook('RTLIMB_CALC_ZG',0,zhook_handle)

  profile%zg = badval

  !-------------------------------------------------
  ! 1)  calculate the mean q values in layers (g/Kg)
  !-------------------------------------------------

  Do i = 1, profile%nlevels - 1
       
    Qav(i) = 0.5_jprb * (profile%q(i) + profile%q(i+1)) &
     &                   *q_ppmv_to_mixratio * 1000.0_jprb

  End Do

  !-------------------------------------------------
  ! 2)  calculate the mean layer T values and virtual temp.
  !-------------------------------------------------

  Do i = 1, profile%nlevels-1

    Tav(i) = 0.5_jprb*(profile%t(i) + profile%t(i+1))
 
    Tvirt(i) = Tav(i)*(1.0_jprb+C_virtual*Qav(i))

  End Do

  !-------------------------------------------------
  ! 3)  search for lowest level
  !-------------------------------------------------

  ibot = profile%nlevels

  Do 
   
    If (profile%p( ibot ) <= psurf .Or. ibot == 2) Exit
    ibot = ibot-1

  End Do

  !-------------------------------------------------
  ! 4)  calculate geopotential 
  !-------------------------------------------------
   
  profile%zg( ibot ) = zgsurf + &
           Rog*Tvirt(ibot-1)*LOG(psurf/profile%p(ibot))
  
  Do i=ibot-1, 1, -1

    profile%zg(i) = profile%zg(i+1) &
      + Rog*Tvirt(i)*LOG(profile%p(i+1)/profile%p(i))

  End Do

  If ( ibot < profile%nlevels ) Then
     Do i=ibot+1, profile%nlevels

        profile%zg(i) = profile%zg(i-1) &
          - Rog*Tvirt(i-1)*LOG(profile%p(i)/profile%p(i-1))

     End Do
  End If

  If (lhook) Call dr_hook('RTLIMB_CALC_ZG',1,zhook_handle)

  Return
    
End Subroutine rtlimb_calc_zg
