!
Subroutine rtlimb_intex_ad(    &
     & klevi     ,&  ! in
     & klevf     ,&  ! in
     & presi     ,&  ! in
     & presi_ad  ,&  ! inout
     & presf     ,&  ! in
     & presf_ad  ,&  ! inout
     & veci      ,&  ! in
     & veci_ad   ,&  ! inout
     & vecf_ad  )    ! in

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels
  ! The routine can deal with ascending as well as descending presi.
  ! This routine allows presi and presf to vary. See rtlimb_inte_ad
  ! if presi and presf are constant. 
  !
  !
  ! Method:
  ! Linear interpolation 
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! 1         09/2004     ECMWF

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


  Implicit None

  !
  ! Subroutine arguments
  !
  Integer(Kind=jpim), Intent(in)    :: klevi ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in)    :: klevf ! number of levels of the final grid
  !
  Real(Kind=jprb),    Intent(in)    :: presi(klevi)    ! initial grid
  Real(Kind=jprb),    Intent(inout) :: presi_ad(klevi) ! ad of initial grid
  Real(Kind=jprb),    Intent(in)    :: presf(klevf)    ! final grid
  Real(Kind=jprb),    Intent(inout) :: presf_ad(klevf) ! ad of final grid
  !
  Real(Kind=jprb),    Intent(in)    :: veci(klevi)    ! initial vec array
  Real(Kind=jprb),    Intent(inout) :: veci_ad(klevi) ! ad of initial vec array
  Real(Kind=jprb),    Intent(in)    :: vecf_ad(klevf) ! ad of final vec array
  !
  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Integer(Kind=jpim) :: ilow, iup, iorient
  Real(Kind=jprb)    :: slope, t1, t2, p1, p2
  Real(Kind=jprb)    :: slope_ad, t1_ad, t2_ad, p1_ad, p2_ad

  Real(Kind=jprb)    :: zhook_handle

  !
  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTEX_AD',0,zhook_handle)

  If ( klevi == 1 ) Then
    Do jkf = 1, klevf
      veci_ad(1) = veci_ad(1) + vecf_ad(jkf)
    End Do
    If (lhook) Call dr_hook('RTLIMB_INTEX_AD',1,zhook_handle)
    Return
  End If

  slope_ad = 0.0_jprb
  t1_ad = 0.0_jprb
  t2_ad = 0.0_jprb
  p1_ad  = 0.0_jprb
  p2_ad  = 0.0_jprb

  If ( presi(1) <= presi(klevi) ) Then
    ilow = 1
    iup  = klevi-1
    iorient = 1
  Else
    ilow = klevi
    iup  = 2
    iorient = -1
  End If

  Do jkf = 1,klevf
     Do jki = ilow, iup, iorient
        p1 = presi(jki)
        p2 = presi(jki+iorient)
        If (presf(jkf) >= p1 .And. presf(jkf) < p2) Then
           t1 = veci(jki)
           t2 = veci(jki+iorient)
           slope = (t1-t2)/(p1-p2)

           t1_ad    = t1_ad + vecf_ad(jkf)
           slope_ad = slope_ad + (presf(jkf)-p1) * vecf_ad(jkf)
           presf_ad(jkf) = presf_ad(jkf) + slope * vecf_ad(jkf)
           p1_ad    = p1_ad - slope * vecf_ad(jkf)

           t1_ad = t1_ad + slope_ad/(p1-p2)
           t2_ad = t2_ad - slope_ad/(p1-p2)
           p1_ad = p1_ad - (t1-t2)/(p1-p2)**2 * slope_ad
           p2_ad = p2_ad + (t1-t2)/(p1-p2)**2 * slope_ad

           slope_ad = 0.0_jprb

           veci_ad(jki) = veci_ad(jki) + t1_ad
           veci_ad(jki+iorient) = veci_ad(jki+iorient) + t2_ad

           t1_ad = 0.0_jprb
           t2_ad = 0.0_jprb

           Exit
           !
        Else If (jki == ilow .And. presf(jkf) < p1 ) Then
           veci_ad(jki) = veci_ad(ilow) + vecf_ad(ilow)
           Exit
        Else If ( jki == iup ) Then
           veci_ad(klevi) = veci_ad(klevi) + vecf_ad(iup+iorient)
           Exit
        End If

        presi_ad(jki) = presi_ad(jki) + p1_ad
        presi_ad(jki+iorient) = presi_ad(jki+iorient) + p2_ad

     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_INTEX_AD',1,zhook_handle)

  Return

End Subroutine rtlimb_intex_ad

