
Subroutine rttov_intex_tl  (klevi    ,  &! in
                          & klevf    ,  &! in
                          & presi_tl ,  &! in
                          & presf_tl ,  &! in
                          & veci_tl  ,  &! in
                          & vecf_tl  ,  &! inout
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

  Use parkind1, Only : jpim , jprb
  Use yomhook , Only : lhook, dr_hook
  
  Implicit None

!* Common variables
  Integer (Kind=jpim), Intent(in) :: klevi                    ! number of levels of the initial grid
  Integer (Kind=jpim), Intent(in) :: klevf                    ! number of levels of the final grid
  
  Real (Kind=jprb), Intent(in), Dimension (klevi) :: presi_fw ! initial grid pressure
  Real (Kind=jprb), Intent(in), Dimension (klevf) :: presf_fw ! final grid pressure
  Real (Kind=jprb), Intent(in), Dimension (klevi) :: presi_tl ! initial grid pressure
  Real (Kind=jprb), Intent(in), Dimension (klevf) :: presf_tl ! final grid pressure
  
  Real (Kind=jprb), Intent (in), Dimension(klevi) :: veci_fw  ! initial vec array
  Real (Kind=jprb), Intent(out), Dimension(klevf) :: vecf_fw  ! final vec array
  Real (Kind=jprb), Intent (in), Dimension(klevi) :: veci_tl  ! initial vec array
  Real (Kind=jprb), Intent(out), Dimension(klevf) :: vecf_tl  ! final vec array
  
!* Local variables
  Real    (Kind=jprb), Dimension (klevi) :: log_presi_fw, log_presi_tl
  Real    (Kind=jprb), Dimension (klevf) :: log_presf_fw, log_presf_tl

  Real    (Kind=jprb) :: log_ptop_fw, log_pbot_fw, log_pmid_fw, slope_fw, offst_fw
  Real    (Kind=jprb) :: log_ptop_tl, log_pbot_tl, log_pmid_tl, slope_tl, offst_tl

  Integer (Kind=jpim) :: ilev, jlev, itop, ibot, icase

  Real(Kind=jprb) :: zhook_handle

  if (lhook) call dr_hook('RTTOV_INTEX_TL',0,zhook_handle)
  
  log_presi_fw (:) = Log (presi_fw (:))
  log_presf_fw (:) = Log (presf_fw (:))
  log_presi_tl (:) = presi_tl (:) / presi_fw (:)
  log_presf_tl (:) = presf_tl (:) / presf_fw (:)
  
  if (presi_fw (1) <= presf_fw (1) .and. presi_fw (klevi) >= presf_fw (klevf)) icase = 1
  if (presi_fw (1) <= presf_fw (1) .and. presi_fw (klevi) <  presf_fw (klevf)) icase = 2
  if (presi_fw (1) >  presf_fw (1) .and. presi_fw (klevi) >= presf_fw (klevf)) icase = 3
  if (presi_fw (1) >  presf_fw (1) .and. presi_fw (klevi) <  presf_fw (klevf)) icase = 4
  
  vecf_fw (:) = -9999.9_JPRB
  vecf_tl (:) = -9999.9_JPRB

!* Common levels
  do ilev = 1, klevf
     log_pmid_fw = log_presf_fw (ilev)
     log_pmid_tl = log_presf_tl (ilev)
	
     do jlev = 1, klevi - 1
        log_ptop_fw = log_presi_fw (jlev)
        log_pbot_fw = log_presi_fw (jlev+1)
        log_ptop_tl = log_presi_tl (jlev)
        log_pbot_tl = log_presi_tl (jlev+1)
	 
        if (log_pmid_fw <= log_pbot_fw .and. log_pmid_fw >= log_ptop_fw) then
	    slope_fw = (veci_fw (jlev) - veci_fw (jlev+1)) / (log_ptop_fw - log_pbot_fw)
	    offst_fw = veci_fw (jlev+1) - slope_fw * log_pbot_fw
	    vecf_fw (ilev) = slope_fw * log_pmid_fw + offst_fw	
	    
	    slope_tl = (veci_tl (jlev) - veci_tl (jlev+1)) / (log_ptop_fw - log_pbot_fw) &
	           & + (veci_fw (jlev) - veci_fw (jlev+1)) * (log_pbot_tl - log_ptop_tl) &
		   & / ((log_ptop_fw - log_pbot_fw) * (log_ptop_fw - log_pbot_fw))
            offst_tl = 	veci_tl (jlev+1) - slope_fw * log_pbot_tl - slope_tl * log_pbot_fw
	    vecf_tl (ilev) = slope_fw * log_pmid_tl + slope_tl * log_pmid_fw + offst_tl   
        endif
     enddo
  enddo     

!* Fixed level bottom below input level bottom
  if (icase == 2 .or. icase == 4) then
      ibot = klevf
      do while (presf_fw (ibot) > presi_fw (klevi))
         vecf_fw (ibot) = veci_fw (klevi)
         vecf_tl (ibot) = veci_tl (klevi)
         ibot = ibot - 1
      enddo
  endif

!* Fixed level top above input level top
  if (icase == 3 .or. icase == 4) then
      itop = 1
      do while (presf_fw (itop) < presi_fw (1))
         vecf_fw (itop) = veci_fw (1)
         vecf_tl (itop) = veci_tl (1)
         itop = itop + 1
      enddo
  endif
  
  if (any (vecf_fw (:) == -9999.9_JPRB) .or. any (vecf_tl (:) == -9999.9_JPRB)) &
    & write (0,*) 'RTTOV_INTERP_TL: Levels missing!!'

  if (lhook) call dr_hook('RTTOV_INTEX_TL',1,zhook_handle)
  
End Subroutine rttov_intex_tl


Subroutine rttov_intex_tl_old( &
      & klevi,   &! in
      & klevf,   &! in
      & presi,   &! in     TL
      & presf,   &! in     TL
      & veci,    &! in     TL
      & vecf,    &! inout  TL
      & presi_d, &! in
      & presf_d, &! in
      & veci_d,  &! in
      & vecf_d  ) ! out 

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
  ! Description:
  ! AD of routine 
  ! to interpolate the array vec from the presi levels to the presf levels
  !
  ! Method:
  ! Linear interpolation in ln(P)
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! 1         03/2001     Original code (F. Chevallier)

  Use parkind1, Only : jpim     ,jprb
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None

  !
  ! Subroutine arguments
  !
  Integer(Kind=jpim), Intent(in) :: klevi      ! number of levels of the initial grid
  Integer(Kind=jpim), Intent(in) :: klevf      ! number of levels of the final grid
  !
  ! TL arrays
  Real(Kind=jprb), Intent(in),    Dimension(klevi) :: presi  ! initial grid
  Real(Kind=jprb), Intent(in),    Dimension(klevf) :: presf  ! final grid
  Real(Kind=jprb), Intent(in),    Dimension(klevi) :: veci   ! initial vec array
  Real(Kind=jprb), Intent(inout), Dimension(klevf) :: vecf   ! final vec array
  ! Direct model arrays
  Real(Kind=jprb), Intent(in),  Dimension(klevi) :: presi_d  ! initial grid
  Real(Kind=jprb), Intent(in),  Dimension(klevf) :: presf_d  ! final grid
  Real(Kind=jprb), Intent(in),  Dimension(klevi) :: veci_d   ! initial vec array
  Real(Kind=jprb), Intent(out), Dimension(klevf) :: vecf_d   ! final vec array

  !


  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Real(Kind=jprb)    :: slope, t1, t2, p1, p2, lp1, lp2
  Real(Kind=jprb)    :: slope_d, t1_d, t2_d, p1_d, p2_d, lp1_d, lp2_d
  !Real, Dimension(klevf,klevi+1) :: zradt
  !Real, Dimension(klevi)  :: lpresi
  Real(Kind=jprb), Dimension(klevf)  :: lpresf
  Real(Kind=jprb), Dimension(klevi)  :: lpresi_d
  Real(Kind=jprb), Dimension(klevf)  :: lpresf_d
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !

  !
  ! -- Direct computation
  !

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEX_TL',0,ZHOOK_HANDLE)
  vecf(:) = -1000._JPRB
  vecf_d(:) = -1000._JPRB
  !zradt(:,:) = -1000.
  !lpresi(:) = presi(:)/presi_d(:)
  lpresf(:) = presf(:)/presf_d(:)
  lpresi_d(:) = Log( presi_d(:) )
  lpresf_d(:) = Log( presf_d(:) )

  Do jkf = 1,klevf
     Do jki = 1,klevi-1
        p1 = presi(jki)
        p1_d = presi_d(jki)
        p2 = presi(jki+1)
        p2_d = presi_d(jki+1)
        lp1 = p1/p1_d
        !lp1_d = Log(p1_d)
        lp1_d = lpresi_d(jki)
        lp2 = p2/p2_d
        !lp2_d = Log(p2_d)
        lp2_d = lpresi_d(jki+1)
        If (presf_d(jkf) >= p1_d .And. presf_d(jkf) < p2_d) Then
           t1 = veci(jki)
           t1_d = veci_d(jki)
           t2 = veci(jki+1)
           t2_d = veci_d(jki+1)
           slope = ((t1-t2)*(lp1_d-lp2_d)-(t1_d-t2_d)*(lp1-lp2))&
                & /(lp1_d-lp2_d)/(lp1_d-lp2_d) 
           slope_d = (t1_d-t2_d)/(lp1_d-lp2_d)
           If (t2_d == 0._JPRB) Then
              slope = 0._JPRB
              slope_d = 0._JPRB
           Endif
           vecf(jkf) = t1 + slope_d*(lpresf(jkf)-lp1) + slope*(lpresf_d(jkf)-lp1_d)
           vecf_d(jkf) = t1_d + slope_d*(lpresf_d(jkf)-lp1_d)
           !zradt(jkf,jki) = 0.
           !
        Else If (jki == 1 .And. presf_d(jkf) < p1_d) Then
           vecf(jkf) = veci(jki)
           vecf_d(jkf) = veci_d(jki)
           !zradt(jkf,jki) = 0.
        Else If (jki == (klevi-1) .And. vecf_d(jkf) == -1000._JPRB ) Then
           vecf(jkf) = veci(klevi)
           vecf_d(jkf) = veci_d(klevi)
        End If
        !zradt(jkf,jki+1) = zradt(jkf,jki)
     End Do
  End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEX_TL',1,ZHOOK_HANDLE)


End Subroutine rttov_intex_tl_old
