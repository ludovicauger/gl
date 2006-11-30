!
Subroutine rtlimb_inte(    &
     & klevi ,&  ! in
     & klevf ,&  ! in
     & presi ,&  ! in
     & presf ,&  ! in
     & veci  ,&  ! in
     & vecf  ,&  ! out
     & ltemp )   ! in

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels.
  ! The routine assumes ascending presi.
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
  Integer(Kind=jpim), Intent(in)  :: klevi ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in)  :: klevf ! number of levels of the final grid
  !
  Real(Kind=jprb),    Intent(in)  :: presi(klevi) ! initial grid
  Real(Kind=jprb),    Intent(in)  :: presf(klevf) ! final grid
  !
  Real(Kind=jprb),    Intent(in)  :: veci(klevi)  ! initial vec array
  Real(Kind=jprb),    Intent(out) :: vecf(klevf)  ! final vec array
  Logical,            Intent(in), Optional :: ltemp ! temperature extrapolation
                                               ! in mesosphere

  ! Local parameters
  !
  Real(Kind=jprb), Parameter   :: dt_by_dlnp = 15._jprb
  Real(Kind=jprb), Parameter   :: lntop = -2.3025851_jprb   ! Log(0.1)
  !
  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Real(Kind=jprb)    :: slope, t1, t2, p1, p2
  Logical            :: ltemp_ext

  Real(Kind=jprb)    :: zhook_handle

  !
  !- End of header --------------------------------------------------------

  If (lhook) Call dr_hook('RTLIMB_INTE',0,zhook_handle)

  vecf(:) = -1000._jprb
  If ( .Not. Present(ltemp) ) Then
     ltemp_ext = .False.
  Else
     ltemp_ext = ltemp
  End If
  Do jkf = 1,klevf
     Do jki = 1,klevi-1
        p1 = presi(jki)
        p2 = presi(jki+1)

        If (presf(jkf) >= p1 .And. presf(jkf) < p2) Then
           t1 = veci(jki)
           t2 = veci(jki+1)
           slope = (t1-t2)/(p1-p2)
           vecf(jkf) = t1 + slope*(presf(jkf)-p1)
           Exit
           !
        Else If (jki == 1 .And. presf(jkf) < p1) Then
           If ( ltemp_ext .And. presf(jkf) < lntop ) Then
              vecf(jkf) = veci(jki) + (presf(jkf) - presi(jki)) *dt_by_dlnp
           Else
              vecf(jkf) = veci(jki)
           End If
           Exit
        Else If (jki == (klevi-1) ) Then
           vecf(jkf) = veci(klevi)
           Exit
        End If
     End Do
  End Do

  If (lhook) Call dr_hook('RTLIMB_INTE',1,zhook_handle)

  Return

End Subroutine rtlimb_inte

