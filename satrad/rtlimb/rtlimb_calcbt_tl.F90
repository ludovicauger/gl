!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_calcbt_tl( &
     nchannels, & ! in
     channels,  & ! in
     coeffs,    & ! in
     rad,       & ! in
     rad_tl     ) ! inout

  ! derivative of inverse Planck function with respect to radiance is
  !
  !                             C1 * C2 * Nu**4
  ! B-1'(R,Nu) = --------------------------------------------- dR
  !                     (    C1 * Nu**3) (     C1 * Nu**3 )**2
  !               R**2 *(1 + ----------) ( Ln( ---------- )
  !                     (         R    ) (        R       )
  !
  ! which can be reduced to the following, with
  !  C1 = C1 * Nu**3
  !  C2 = C2 * Nu
  !
  !                  C1 * B-1(R,Nu)**2
  ! B-1'(R,Nu) = ----------------------- dR
  !                  C2 * R * (R + C1)
  !

  Use rtlimb_types, Only : &
       rtlimb_coef     ,   &
       radiance_type

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Type(rtlimb_coef),   Intent(in)    :: coeffs
  Type(radiance_Type), Intent(in)    :: rad	! rad%clear 
  Type(radiance_Type), Intent(inout) :: rad_tl  
		! input  rad_tl%clear
		! output rad_tl%bt_clear

  !local variables:
  Real(Kind=jprb)    :: tstar
  Real(Kind=jprb)    :: tstar_tl
  Integer(Kind=jpim) :: chan,i

  Real(Kind=jprb)    :: zhook_handle

  !-------------------------------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_CALCBT_TL',0,zhook_handle)

  Do i = 1, nchannels

     If ( channels(i) == 0 ) Cycle

     chan = channels(i)
     !clear radiance
     If ( rad%clear(i) /= 0.0_jprb ) Then
       ! T star for direct model
       tstar = coeffs%ff_bco(chan) + coeffs%ff_bcs(chan) * rad%bt_clear(i)
       ! TL 
       tstar_tl = coeffs%planck1(chan) * tstar**2 /&
            & ( coeffs%planck2(chan) * rad%clear(i) * ( rad%clear(i) + coeffs%planck1(chan) ))&
            & * rad_tl%clear(i)
     Else
       tstar_tl = 0.0_jprb
     End If  
     rad_tl%bt_clear(i) = tstar_tl / coeffs%ff_bcs(chan)
    

  End Do

  If (lhook) Call dr_hook('RTLIMB_CALCBT_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_calcbt_tl
