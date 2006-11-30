!
Subroutine rtlimb_intex_tl(    &
     & klevi     ,&  ! in
     & klevf     ,&  ! in
     & presi     ,&  ! in
     & presi_tl  ,&  ! in
     & presf     ,&  ! in
     & presf_tl  ,&  ! in
     & veci      ,&  ! in
     & veci_tl   ,&  ! in
     & vecf      ,&  ! out
     & vecf_tl  )    ! out

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels.
  ! The routine can deal with ascending as well as descending presi.
  ! This routine allows presi and presf to vary. See rtlimb_inte_tl
  ! if presi and presf are constant. 
  !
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
  Integer(Kind=jpim), Intent(in) :: klevi ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in) :: klevf ! number of levels of the final grid
  !
  Real(Kind=jprb),    Intent(in)  :: presi(klevi)    ! initial grid
  Real(Kind=jprb),    Intent(in)  :: presi_tl(klevi) ! perturb of initial grid
  Real(Kind=jprb),    Intent(in)  :: presf(klevf)    ! final grid
  Real(Kind=jprb),    Intent(in)  :: presf_tl(klevf) ! perturb of final grid
  !
  Real(Kind=jprb),    Intent(in)  :: veci(klevi)    ! initial vec array
  Real(Kind=jprb),    Intent(in)  :: veci_tl(klevi) ! perturb of initial vec array
  Real(Kind=jprb),    Intent(out) :: vecf(klevf)    ! final vec array
  Real(Kind=jprb),    Intent(out) :: vecf_tl(klevf) ! perturb of final vec array
  !
  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Integer(Kind=jpim) :: ilow, iup, iorient
  Real(Kind=jprb)    :: slope, t1, t2, p1, p2
  Real(Kind=jprb)    :: slope_tl, t1_tl, t2_tl, p1_tl, p2_tl

  Real(Kind=jprb)    :: zhook_handle

  !
  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTEX_TL',0,zhook_handle)


  If ( klevi == 1 ) Then
    vecf(:)    = veci(1)
    vecf_tl(:) = veci_tl(1)
    If (lhook) Call dr_hook('RTLIMB_INTEX_TL',1,zhook_handle)
    Return
  End If

  vecf(:)    = -1000._jprb
  vecf_tl(:) = 0._jprb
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
        p1_tl = presi_tl(jki)
        p2_tl = presi_tl(jki+iorient)

        If (presf(jkf) >= p1 .And. presf(jkf) < p2) Then
           t1 = veci(jki)
           t2 = veci(jki+iorient)
           slope = (t1-t2)/(p1-p2)

           t1_tl = veci_tl(jki)
           t2_tl = veci_tl(jki+iorient)
           slope_tl = (t1_tl-t2_tl)/(p1-p2) - (t1-t2)/(p1-p2)**2 * p1_tl  &
                      + (t1-t2)/(p1-p2)**2 * p2_tl

           vecf(jkf) = t1 + slope*(presf(jkf)-p1)
           vecf_tl(jkf) = t1_tl + slope_tl*(presf(jkf)-p1)  &
                                + slope*(presf_tl(jkf)-p1_tl)
           Exit
           !
        Else If (jki == ilow .And. presf(jkf) < p1) Then
           vecf(jkf) = veci(ilow)
           vecf_tl(jkf) = veci_tl(ilow)
           Exit
        Else If (jki == iup ) Then
           vecf(jkf) = veci(iup+iorient)
           vecf_tl(jkf) = veci_tl(iup+iorient)
           Exit
        End If
     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_INTEX_TL',1,zhook_handle)

  Return

End Subroutine rtlimb_intex_tl

