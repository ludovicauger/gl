
Subroutine rttov_intex_ad  (klevi    ,  &! in
                          & klevf    ,  &! in
                          & presi_ad ,  &! in
                          & presf_ad ,  &! in
                          & veci_ad  ,  &! in
                          & vecf_ad  ,  &! inout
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
  Integer (Kind=jpim), Intent (in) :: klevi                    ! number of levels of the initial grid
  Integer (Kind=jpim), Intent (in) :: klevf                    ! number of levels of the final grid
  
  Real (Kind=jprb), Intent    (in), Dimension (klevi) :: presi_fw ! initial grid pressure
  Real (Kind=jprb), Intent    (in), Dimension (klevf) :: presf_fw ! final grid pressure
  Real (Kind=jprb), Intent (inout), Dimension (klevi) :: presi_ad ! initial grid pressure
  Real (Kind=jprb), Intent (inout), Dimension (klevf) :: presf_ad ! final grid pressure
  
  Real (Kind=jprb), Intent    (in), Dimension(klevi) :: veci_fw  ! initial vec array
  Real (Kind=jprb), Intent   (out), Dimension(klevf) :: vecf_fw  ! final vec array
  Real (Kind=jprb), Intent (inout), Dimension(klevi) :: veci_ad  ! initial vec array
  Real (Kind=jprb), Intent (inout), Dimension(klevf) :: vecf_ad  ! final vec array
  
!* Local variables
  Real    (Kind=jprb), Dimension (klevi) :: log_presi_fw, log_presi_ad
  Real    (Kind=jprb), Dimension (klevf) :: log_presf_fw, log_presf_ad

  Real    (Kind=jprb) :: log_ptop_fw, log_pbot_fw, log_pmid_fw, slope_fw, offst_fw, zhelp
  Real    (Kind=jprb) :: log_ptop_ad, log_pbot_ad, log_pmid_ad, slope_ad, offst_ad

  Integer (Kind=jpim) :: ilev, jlev, itop, ibot, icase

  Real(Kind=jprb) :: zhook_handle

  if (lhook) call dr_hook('RTTOV_INTEX_AD',0,zhook_handle)

!*** Forward part
  log_presi_fw (:) = log (presi_fw (:))
  log_presf_fw (:) = log (presf_fw (:))
  
  if (presi_fw (1) <= presf_fw (1) .and. presi_fw (klevi) >= presf_fw (klevf)) icase = 1
  if (presi_fw (1) <= presf_fw (1) .and. presi_fw (klevi) <  presf_fw (klevf)) icase = 2
  if (presi_fw (1) >  presf_fw (1) .and. presi_fw (klevi) >= presf_fw (klevf)) icase = 3
  if (presi_fw (1) >  presf_fw (1) .and. presi_fw (klevi) <  presf_fw (klevf)) icase = 4
  
  vecf_fw (:) = -9999.9_JPRB

!* Common levels
  do ilev = 1, klevf
     log_pmid_fw = log_presf_fw (ilev)
	
     do jlev = 1, klevi - 1
        log_ptop_fw = log_presi_fw (jlev)
        log_pbot_fw = log_presi_fw (jlev+1)
	 
        if (log_pmid_fw <= log_pbot_fw .and. log_pmid_fw >= log_ptop_fw) then
	    slope_fw = (veci_fw (jlev) - veci_fw (jlev+1)) / (log_ptop_fw - log_pbot_fw)
	    offst_fw = veci_fw (jlev+1) - slope_fw * log_pbot_fw
	    vecf_fw (ilev) = slope_fw * log_pmid_fw + offst_fw	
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
  
!*** Adjoint part
!* Fixed level top above input level top
  if (icase == 3 .or. icase == 4) then
      itop = 1
      do while (presf_fw (itop) < presi_fw (1))
         veci_ad (1)    = veci_ad (1) + vecf_ad (itop)
         vecf_ad (itop) = 0.0_JPRB
         itop = itop + 1
      enddo
  endif
  
!* Fixed level bottom below input level bottom
  if (icase == 2 .or. icase == 4) then
      ibot = klevf
      do while (presf_fw (ibot) > presi_fw (klevi))
         veci_ad (klevi) = veci_ad (klevi) + vecf_ad (ibot)
         vecf_ad (ibot)  = 0.0_JPRB
         ibot = ibot - 1
      enddo
  endif

!* Common levels
  log_presi_ad (:) = 0.0_JPRB
  log_presf_ad (:) = 0.0_JPRB

  log_pmid_ad = 0.0_JPRB
  log_ptop_ad = 0.0_JPRB
  log_pbot_ad = 0.0_JPRB
  
  offst_ad = 0.0_JPRB
  slope_ad = 0.0_JPRB

  do ilev = 1, klevf
     log_pmid_fw = log_presf_fw (ilev)
  
     do jlev = 1, klevi - 1
        log_ptop_fw = log_presi_fw (jlev)
        log_pbot_fw = log_presi_fw (jlev+1)

        if (log_pmid_fw <= log_pbot_fw .and. log_pmid_fw >= log_ptop_fw) then
	    slope_fw = (veci_fw (jlev) - veci_fw (jlev+1)) / (log_ptop_fw - log_pbot_fw)
	    offst_fw = veci_fw (jlev+1) - slope_fw * log_pbot_fw
	    vecf_fw (ilev) = slope_fw * log_pmid_fw + offst_fw	

	    offst_ad    = offst_ad    +               vecf_ad (ilev)
	    slope_ad    = slope_ad    + log_pmid_fw * vecf_ad (ilev)
            log_pmid_ad = log_pmid_ad + slope_fw    * vecf_ad (ilev)	    
	    vecf_ad (ilev) = 0.0_JPRB
	    
	    slope_ad    = slope_ad    - log_pbot_fw * offst_ad
	    log_pbot_ad = log_pbot_ad - slope_fw    * offst_ad
	    veci_ad (jlev+1) = veci_ad (jlev+1)         + offst_ad
	    offst_ad = 0.0_JPRB
	    
	    zhelp = (veci_fw (jlev) - veci_fw (jlev+1)) &
	        & / ((log_ptop_fw - log_pbot_fw) * (log_ptop_fw - log_pbot_fw))		
	    
	    log_ptop_ad = log_ptop_ad - zhelp * slope_ad
	    log_pbot_ad = log_pbot_ad + zhelp * slope_ad
	    
	    zhelp = (log_ptop_fw - log_pbot_fw)
	    
	    veci_ad (jlev+1) = veci_ad (jlev+1) - slope_ad / zhelp
	    veci_ad (jlev)   = veci_ad (jlev)   + slope_ad / zhelp
	    slope_ad = 0.0_JPRB
        endif
        log_presi_ad (jlev+1) = log_presi_ad (jlev+1) + log_pbot_ad
        log_pbot_ad = 0.0_JPRB
        log_presi_ad (jlev)   = log_presi_ad (jlev)   + log_ptop_ad
        log_ptop_ad = 0.0_JPRB
     enddo
     
     log_presf_ad (ilev) = log_presf_ad (ilev) + log_pmid_ad
     log_pmid_ad = 0.0_JPRB     
  enddo   
   
  vecf_ad (:) = 0.0_JPRB
  
  presi_ad     (:) = presi_ad (:) + log_presi_ad (:) / presi_fw (:)
  log_presi_ad (:) = 0.0_JPRB
  presf_ad     (:) = presf_ad (:) + log_presf_ad (:) / presf_fw (:)
  log_presf_ad (:) = 0.0_JPRB     
  
  if (any (vecf_fw (:) == -9999.9_JPRB) .or. any (vecf_ad (:) == -9999.9_JPRB)) &
    & write (0,*) 'RTTOV_INTERP_AD: Levels missing!!'
    
  if (lhook) call dr_hook('RTTOV_INTEX_AD',1,zhook_handle)
    
End Subroutine rttov_intex_ad


Subroutine rttov_intex_ad_old( &
      & klevi,   &! in
      & klevf,   &! in
      & presi,   &! inout  AD
      & presf,   &! inout  AD
      & veci,    &! inout  AD
      & vecf,    &! inout  AD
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
  ! to interpolate the array vec from the presi levels to presf levels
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
  ! AD arrays
  Real(Kind=jprb), Intent(inout), Dimension(klevi) :: presi ! initial grid
  Real(Kind=jprb), Intent(inout), Dimension(klevf) :: presf ! final grid
  Real(Kind=jprb), Intent(inout), Dimension(klevi) :: veci  ! initial vec array
  Real(Kind=jprb), Intent(inout), Dimension(klevf) :: vecf  ! final vec array
  ! Direct model arrays
  Real(Kind=jprb), Intent(in),  Dimension(klevi) :: presi_d ! initial grid
  Real(Kind=jprb), Intent(in),  Dimension(klevf) :: presf_d ! final grid
  Real(Kind=jprb), Intent(in),  Dimension(klevi) :: veci_d  ! initial vec array
  Real(Kind=jprb), Intent(out), Dimension(klevf) :: vecf_d  ! final vec array

  !


  ! Local scalars :
  !
  Integer(Kind=jpim) :: jki, jkf
  Real(Kind=jprb)    :: slope, t1, t2, p1, p2, lp1, lp2
  Real(Kind=jprb)    :: slope_d, t1_d, t2_d, p1_d, p2_d, lp1_d, lp2_d
  Real(Kind=jprb), Dimension(klevi,klevf) :: slope_d2
  Real(Kind=jprb), Dimension(klevf,klevi+1) :: zradt
  Real(Kind=jprb), Dimension(klevi)  :: lpresi
  Real(Kind=jprb), Dimension(klevf)  :: lpresf
  Real(Kind=jprb), Dimension(klevi)  :: lpresi_d
  Real(Kind=jprb), Dimension(klevf)  :: lpresf_d
REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !

  !
  ! -- Direct computation
  !

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEX_AD',0,ZHOOK_HANDLE)
  vecf_d(:) = -1000._JPRB
  zradt(:,:) = -1000._JPRB
  lpresi_d(:) = Log( presi_d(:) )
  lpresf_d(:) = Log( presf_d(:) )

  Do jkf = 1,klevf
     Do jki = 1,klevi-1
        p1_d = presi_d(jki)
        p2_d = presi_d(jki+1)
        lp1_d = lpresi_d(jki)
        lp2_d = lpresi_d(jki+1)
        If (presf_d(jkf) >= p1_d .And. presf_d(jkf) < p2_d) Then
           t1_d = veci_d(jki)
           t2_d = veci_d(jki+1)
           slope_d = (t1_d-t2_d)/(lp1_d-lp2_d)
           If (t2_d == 0._JPRB) Then
              slope_d2(jki,jkf) = 0._JPRB
           Else
              slope_d2(jki,jkf) = slope_d
           Endif
           vecf_d(jkf) = t1_d + slope_d2(jki,jkf)*(lpresf_d(jkf)-lp1_d)
           zradt(jkf,jki) = 0._JPRB
           !
        Else If (jki == 1 .And. presf_d(jkf) < p1_d) Then
           vecf_d(jkf) = veci_d(jki)
           zradt(jkf,jki) = 0._JPRB
        Else If (jki == (klevi-1) .And. vecf_d(jkf) == -1000._JPRB ) Then
           vecf_d(jkf) = veci_d(klevi)
        End If
        zradt(jkf,jki+1) = zradt(jkf,jki)
     End Do
  End Do

  !
  ! -- Adjoint computation
  !

  lpresi(:) = 0._JPRB
  lpresf(:) = 0._JPRB
  Do jkf = klevf,1,-1
     Do jki = klevi-1, 1, -1
        p1 = 0._JPRB
        p2 = 0._JPRB
        lp1 = 0._JPRB
        lp2 = 0._JPRB
        p1_d = presi_d(jki)
        p2_d = presi_d(jki+1)
        lp1_d = lpresi_d(jki)
        lp2_d = lpresi_d(jki+1)
        If (presf_d(jkf) >= p1_d .And. presf_d(jkf) < p2_d) Then
           t1_d = veci_d(jki)
           t2_d = veci_d(jki+1)
           t1 = 0._JPRB
           t2 = 0._JPRB
           slope = 0._JPRB
           !
           t1 = t1 + vecf(jkf)
           slope = slope + (lpresf_d(jkf)-lp1_d) * vecf(jkf)
           lpresf(jkf) = lpresf(jkf) + slope_d2(jki,jkf) * vecf(jkf)
           lp1 = lp1 - slope_d2(jki,jkf) * vecf(jkf)
           vecf(jkf) = 0._JPRB
           If (t2_d == 0._JPRB) slope = 0._JPRB
           t1 = t1 + slope / (lp1_d-lp2_d)
           t2 = t2 - slope / (lp1_d-lp2_d)
           lp1 = lp1 - slope * (t1_d-t2_d)/(lp1_d-lp2_d)/(lp1_d-lp2_d)
           lp2 = lp2 + slope * (t1_d-t2_d)/(lp1_d-lp2_d)/(lp1_d-lp2_d)
           veci(jki+1) = veci(jki+1) + t2
           t2 = 0._JPRB
           veci(jki) = veci(jki) + t1
           t1 = 0._JPRB
        Else If (jki == 1 .And. presf_d(jkf) < p1_d) Then
           veci(jki) = veci(jki) + vecf(jkf)
           vecf(jkf) = 0._JPRB
        Else If (jki == (klevi-1) .And. zradt(jkf,jki) == -1000._JPRB ) Then
           veci(klevi) = veci(klevi) + vecf(jkf)
           vecf(jkf) = 0._JPRB
        End If
        lpresi(jki+1) = lpresi(jki+1) + lp2
        lpresi(jki) = lpresi(jki) + lp1
        presi(jki+1) = presi(jki+1) + p2
        presi(jki) = presi(jki) + p1
     End Do
  End Do

  presf(:) = presf(:) + lpresf(:)/presf_d(:)
  presi(:) = presi(:) + lpresi(:)/presi_d(:)

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEX_AD',1,ZHOOK_HANDLE)


End Subroutine rttov_intex_ad_old
