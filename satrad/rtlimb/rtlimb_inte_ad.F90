!
Subroutine rtlimb_inte_ad(    &
     & klevi   ,&  ! in
     & klevf   ,&  ! in
     & presi   ,&  ! in
     & presf   ,&  ! in
     & veci_ad ,&  ! out
     & vecf_ad )   ! in

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels.
  ! The routine assumes ascending presi.
  ! This routine assumes presi and presf do not vary. See rtlimb_intex_ad
  ! for linear interpolation with variable presi and presf.
  !
  !
  ! Method:
  ! Linear interpolation 
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! 1         09/2002     ECMWF

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

  !
  ! Subroutine arguments
  !
  Integer(Kind=jpim), Intent(in) :: klevi ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in) :: klevf ! number of levels of the final grid
  !
  Real(Kind=jprb), Intent(in)    :: presi(klevi) ! initial grid
  Real(Kind=jprb), Intent(in)    :: presf(klevf) ! final grid
  !
  Real(Kind=jprb), Intent(inout) :: veci_ad(klevi) ! initial vec array
  Real(Kind=jprb), Intent(inout) :: vecf_ad(klevf) ! final vec array

  !
  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Real(Kind=jprb)    :: p1, p2
  Real(Kind=jprb)    :: slope_ad, t1_ad, t2_ad

  Real(Kind=jprb)    :: zhook_handle

  !
  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTE_AD',0,zhook_handle)

  t1_ad = 0.0_jprb
  t2_ad = 0.0_jprb
  slope_ad = 0.0_jprb

  Do jkf = 1, klevf
     Do jki = 1, klevi-1
        p1 = presi(jki)
        p2 = presi(jki+1)

        If (presf(jkf) >= p1 .And. presf(jkf) < p2) Then

           t1_ad    = t1_ad + vecf_ad(jkf)
           slope_ad = slope_ad + (presf(jkf)-p1) * vecf_ad(jkf)

           t1_ad    = t1_ad + slope_ad/(p1-p2)
           t2_ad    = t2_ad - slope_ad/(p1-p2)
           slope_ad = 0.0_jprb

           veci_ad(jki)   = veci_ad(jki)   + t1_ad
           veci_ad(jki+1) = veci_ad(jki+1) + t2_ad

           t1_ad = 0.0_jprb
           t2_ad = 0.0_jprb
           Exit
           !
        Else If (jki == 1 .And. presf(jkf) < p1) Then
           veci_ad(jki) = veci_ad(jki) + vecf_ad(jkf)
           Exit
        Else If (jki == (klevi-1) ) Then
           veci_ad(klevi) = veci_ad(klevi) + vecf_ad(jkf)
           Exit
        End If
     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_INTE_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_inte_ad

