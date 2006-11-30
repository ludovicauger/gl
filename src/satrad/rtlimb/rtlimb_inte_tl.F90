!
Subroutine rtlimb_inte_tl(    &
     & klevi   ,&  ! in
     & klevf   ,&  ! in
     & presi   ,&  ! in
     & presf   ,&  ! in
     & veci_tl ,&  ! in
     & vecf_tl )   ! out

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels
  ! The routine assumes ascending presi.
  ! This routine assumes presi and presf do not vary. See rtlimb_intex_tl
  ! for linear interpolation with variable presi and presf.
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
  Integer(Kind=jpim), Intent(in)  :: klevi ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in)  :: klevf ! number of levels of the final grid
  !
  Real(Kind=jprb),    Intent(in)  :: presi(klevi) ! initial grid
  Real(Kind=jprb),    Intent(in)  :: presf(klevf) ! final grid
  !
  Real(Kind=jprb),    Intent(in)  :: veci_tl(klevi)  ! initial vec array
  Real(Kind=jprb),    Intent(out) :: vecf_tl(klevf)  ! final vec array
  !
  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Real(Kind=jprb)    :: p1, p2
  Real(Kind=jprb)    :: slope_tl, t1_tl, t2_tl

  Real(Kind=jprb)    :: zhook_handle

  !
  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTE_TL',0,zhook_handle)

  vecf_tl(:) = -1000._jprb

  Do jkf = 1,klevf
     Do jki = 1,klevi-1
        p1 = presi(jki)
        p2 = presi(jki+1)

        If (presf(jkf) >= p1 .And. presf(jkf) < p2) Then
           t1_tl = veci_tl(jki)
           t2_tl = veci_tl(jki+1)
           slope_tl = (t1_tl-t2_tl)/(p1-p2)
           vecf_tl(jkf) = t1_tl + slope_tl*(presf(jkf)-p1)
           Exit
           !
        Else If (jki == 1 .And. presf(jkf) < p1) Then
           vecf_tl(jkf) = veci_tl(jki)
           Exit
        Else If (jki == (klevi-1) .And. vecf_tl(jkf) == -1000._jprb ) Then
           vecf_tl(jkf) = veci_tl(klevi)
           Exit
        End If
     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_INTE_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_inte_tl

