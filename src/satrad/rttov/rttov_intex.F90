Subroutine rttov_intex  (klevi    ,  &! in
                       & klevf    ,  &! in
                       & presi_fw ,  &! in
                       & presf_fw ,  &! in
                       & veci_fw  ,  &! in
                       & vecf_fw  )   ! out

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels
  !
  ! Copyright:
  !
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  !
  ! Method:
  ! Linear interpolation in ln(P)
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! 1         09/2002     ECMWF
  ! 1.0       04/12/2003  Optimisation (J Hague and D Salmond ECMWF)
  ! 2         20/05/2005  Recoded (P Bauer ECMWF)
  !           13/09/2006  Optimised (M Hamrud ECMWF)

  Use parkind1, Only : jpim , jprb
  Use yomhook , Only : lhook, dr_hook
  
  Implicit None

!* Common variables
  Integer (Kind=jpim), Intent (in) :: klevi                    ! number of levels of the initial grid
  Integer (Kind=jpim), Intent (in) :: klevf                    ! number of levels of the final grid
  
  Real (Kind=jprb), Intent  (in), Dimension (klevi) :: presi_fw ! initial grid pressure
  Real (Kind=jprb), Intent  (in), Dimension (klevf) :: presf_fw ! final grid pressure
  
  Real (Kind=jprb), Intent  (in), Dimension (klevi) :: veci_fw  ! initial vec array
  Real (Kind=jprb), Intent (out), Dimension (klevf) :: vecf_fw  ! final vec array
  
!* Local variables
  Real    (Kind=jprb), Dimension (klevi) :: log_presi_fw
  Real    (Kind=jprb), Dimension (klevf) :: log_presf_fw
  
  Real    (Kind=jprb) :: log_ptop_fw, log_pbot_fw, log_pmid_fw, slope_fw, offst_fw
  Integer (Kind=jpim) :: ilev, jlev, itop, ibot, icase,ilevbot

  Real(Kind=jprb) :: zhook_handle

  if (lhook) call dr_hook('RTTOV_INTEX',0,zhook_handle)

  log_presi_fw (:) = Log (presi_fw (:))
  log_presf_fw (:) = Log (presf_fw (:))
  
  if (presi_fw (1) <= presf_fw (1) .and. presi_fw (klevi) >= presf_fw (klevf)) icase = 1
  if (presi_fw (1) <= presf_fw (1) .and. presi_fw (klevi) <  presf_fw (klevf)) icase = 2
  if (presi_fw (1) >  presf_fw (1) .and. presi_fw (klevi) >= presf_fw (klevf)) icase = 3
  if (presi_fw (1) >  presf_fw (1) .and. presi_fw (klevi) <  presf_fw (klevf)) icase = 4
  
  vecf_fw (:) = -9999.9_JPRB

!* Common levels

  ilevbot = 1
  do ilev = 1, klevf
     log_pmid_fw = log_presf_fw (ilev)
	
     do jlev = ilevbot, klevi - 1
        log_ptop_fw = log_presi_fw (jlev)
        log_pbot_fw = log_presi_fw (jlev+1)
	 
        if (log_pmid_fw <= log_pbot_fw .and. log_pmid_fw >= log_ptop_fw) then
	    slope_fw = (veci_fw (jlev) - veci_fw (jlev+1)) / (log_ptop_fw - log_pbot_fw)
	    offst_fw = veci_fw (jlev+1) - slope_fw * log_pbot_fw
	    vecf_fw (ilev) = slope_fw * log_pmid_fw + offst_fw
            ilevbot = jlev
            exit
        endif
     enddo
  enddo     

!* Fixed level bottom below input level bottom
  if (icase == 2 .or. icase == 4) then
      ibot = klevf
      do while (presf_fw (ibot) > presi_fw (klevi))
         vecf_fw (ibot) = veci_fw (klevi)
         ibot = ibot - 1
      enddo
  endif

!* Fixed level top above input level top
  if (icase == 3 .or. icase == 4) then
      itop = 1
      do while (presf_fw (itop) < presi_fw (1))
         vecf_fw (itop) = veci_fw (1)
         itop = itop + 1
      enddo
  endif
  
  if (any (vecf_fw (:) == -9999.9_JPRB)) write (0,*) 'RTTOV_INTERP: Levels missing!!'

  if (lhook) call dr_hook('RTTOV_INTEX',1,zhook_handle)

End Subroutine rttov_intex
!
Subroutine rttov_INTEX_old(    &
      & klevi ,  &! in
      & klevf ,  &! in
      & presi ,  &! in
      & presf ,  &! in
      & veci  ,  &! in
      & vecf  )   ! out 

  ! Description:
  ! To interpolate the array vec from the presi levels to presf levels
  !
  ! Copyright:
  !
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  !
  ! Method:
  ! Linear interpolation in ln(P)
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! 1         09/2002     ECMWF
  ! 1.0       04/12/2003  Optimisation (J Hague and D Salmond ECMWF)

  Use parkind1, Only : jpim     ,jprb
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None

  !
  ! Subroutine arguments
  !
  Integer(Kind=jpim), Intent(in) :: klevi      ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in) :: klevf      ! number of levels of the final grid
  !
  Real(Kind=jprb), Intent(in), Dimension(klevi)  :: presi ! initial grid
  Real(Kind=jprb), Intent(in), Dimension(klevf)  :: presf ! final grid
  !
  Real(Kind=jprb), Intent(in), Dimension(klevi)  :: veci  ! initial vec array
  Real(Kind=jprb), Intent(out), Dimension(klevf) :: vecf  ! final vec array
  !

  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Integer(Kind=jpim) :: jhi, jlo
  Real(Kind=jprb)    :: slope, t1, t2, p1, p2, lp1, lp2
  Real(Kind=jprb), Dimension(klevi)  :: lpresi
  Real(Kind=jprb), Dimension(klevf)  :: lpresf
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !
  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEX',0,ZHOOK_HANDLE)
  vecf(:) = -1000._JPRB
  lpresi(:) = Log( presi(:) )
  lpresf(:) = Log( presf(:) )

  do jkf = 1,klevf-1
    if(presf(jkf+1) < presf(jkf)) exit
  enddo

  do jki = 1,klevi-1
    if(presi(jki+1) < presi(jki)) exit
  enddo

  if(jki /= klevi .OR. jkf /= klevf) THEN
  if(jki /= klevi) write(0,*) (presi(jki),jki=1,klevi)
  if(jkf /= klevf) write(0,*) (presf(jkf),jkf=1,klevf)

  Do jkf = 1,klevf
     Do jki = 1,klevi-1
        p1 = presi(jki)
        p2 = presi(jki+1)
        lp1 = lpresi(jki)
        lp2 = lpresi(jki+1)
        If (presf(jkf) >= p1 .And. presf(jkf) < p2) Then
           t1 = veci(jki)
           t2 = veci(jki+1)
           slope = (t1-t2)/(lp1-lp2)
           If (t2 == 0._JPRB) slope = 0._JPRB
           vecf(jkf) = t1 + slope*(lpresf(jkf)-lp1)
           !
        Else If (jki == 1 .And. presf(jkf) < p1) Then
           vecf(jkf) = veci(jki)
        Else If (jki == (klevi-1) .And. vecf(jkf) == -1000._JPRB ) Then
           vecf(jkf) = veci(klevi)
        End If
     End Do
  End Do

  ELSE

  jkf = 1
  Do While (presf(jkf) < presi(1))
    vecf(jkf) = veci(1)
    jkf = jkf+1
  End Do
  jlo=jkf

  jkf = klevf
  Do While (presf(jkf) >= presi(klevi))
    vecf(jkf) = veci(klevi)
    jkf = jkf-1
  End Do
  jhi = jkf

  jki = 1
  do jkf = jlo,jhi
    Do While (presf(jkf) >= presi(jki+1)) 
      jki=jki+1
    End Do
    p1 = presi(jki)
    p2 = presi(jki+1)
    lp1 = lpresi(jki)
    lp2 = lpresi(jki+1)
    t1 = veci(jki)
    t2 = veci(jki+1)
    slope = (t1-t2)/(lp1-lp2)
    if (t2 == 0._JPRB) slope = 0._JPRB
    vecf(jkf) = t1 + slope*(lpresf(jkf)-lp1)
  End Do

  ENDIF

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEX',1,ZHOOK_HANDLE)

End Subroutine rttov_INTEX_old
