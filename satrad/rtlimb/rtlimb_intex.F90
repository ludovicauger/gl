!
Subroutine rtlimb_intex(    &
     & klevi ,&  ! in
     & klevf ,&  ! in
     & presi ,&  ! in
     & presf ,&  ! in
     & veci  ,&  ! in
     & vecf  )   ! out

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels
  ! The routine can deal with ascending as well as descending presi.
  !
  ! Method:
  ! Linear interpolation 
  !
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
  Integer(Kind=jpim), Intent(in)  :: klevi ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in)  :: klevf ! number of levels of the final grid
  !
  Real(Kind=jprb),    Intent(in)  :: presi(klevi) ! initial grid
  Real(Kind=jprb),    Intent(in)  :: presf(klevf) ! final grid
  !
  Real(Kind=jprb),    Intent(in)  :: veci(klevi)  ! initial vec array
  Real(Kind=jprb),    Intent(out) :: vecf(klevf)  ! final vec array
  !
  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Integer(Kind=jpim) :: ilow, iup, iorient
  Real(Kind=jprb)    :: slope, t1, t2, p1, p2

  Real(Kind=jprb)    :: zhook_handle

  !
  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTEX',0,zhook_handle)

  If ( klevi == 1 ) Then
    vecf(:) = veci(1)
    If (lhook) Call dr_hook('RTLIMB_INTEX',1,zhook_handle)
    Return
  End If

  vecf(:) = -1000._jprb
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
           vecf(jkf) = t1 + slope*(presf(jkf)-p1)
           Exit
           !
        Else If (jki == ilow .And. presf(jkf) < p1) Then
           vecf(jkf) = veci(ilow)
           Exit
        Else If (jki == iup ) Then
           vecf(jkf) = veci(iup+iorient)
           Exit
        End If
     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_INTEX',1,zhook_handle)

  Return

End Subroutine rtlimb_intex

