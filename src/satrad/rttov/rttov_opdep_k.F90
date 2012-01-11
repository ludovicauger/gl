Subroutine rttov_opdep_k( &
      & nchannels,      &! in
      & nprofiles,      &! in
      & nlevels,        &! in
      & channels,       &! in
      & lprofiles,      &! in
      & predictors,     &! in
      & predictors_k,   &! inout
      & aux,            &! in
      & aux_k,          &! inout
      & coef,           &! in
      & opdp_path,      &! in
      & opdp_path_k,    &! inout
      & opdp_ref)

! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0
!  1.1    26/09/2003  Modified to allow for multiple polarisations (S English)
!  1.2    29/03/2005  Add end of header comment (J. Cameron)
!  1.3    01/06/2005  Marco Matricardi (ECMWF):
!            --       Computation ov variable OD_SFRAC added.
!  1.4    08/01/2007  Modified line in section 5 to reporduce rttov87 (RSaunders) 
!  1.5    09/02/2007  Removed polarisation index.
! Adjoint variables
! input transmission_k% tau_surf and transmission_k% tau_layer set inside integrate_k
!
! input/output aux_k
!
! output predictors_k initialised inside rttov_k (need input
!    intent for memory allocation in calling routine)
!

  Use rttov_const, Only: &
        & sensor_id_mw 
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & predictors_Type,&
        & opdp_path_Type  ,&
        & profile_aux

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),     Intent(in)    :: nchannels
  Integer(Kind=jpim),     Intent(in)    :: nprofiles
  Integer(Kind=jpim),     Intent(in)    :: nlevels
  Integer(Kind=jpim),     Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),     Intent(in)    :: lprofiles(nchannels)
  Type(predictors_Type),  Intent(in)    :: predictors
  Type(predictors_Type),  Intent(inout) :: predictors_k
  Type(rttov_coef),       Intent(in)    :: coef
  Type(profile_aux),      Intent(in)    :: aux( nprofiles )
  Type(profile_aux),      Intent(inout) :: aux_k( nchannels )
  Type(opdp_path_Type),   Intent(in)    :: opdp_path               ! optical depths
  Type(opdp_path_Type),   Intent(inout) :: opdp_path_k           
  Real(Kind=jprb),        Intent(in)    :: opdp_ref(nlevels,nchannels)

!INTF

  !local variables:
  Real(Kind=jprb) :: opticaldepth_k(nlevels,nchannels)
  Real(Kind=jprb),  Pointer :: debye_prof(:,:)
  Real(Kind=jprb),  Pointer :: debye_prof_k(:,:)
  Integer(Kind=jpim) :: lev,chan,j,ist
  Integer(Kind=jpim) :: prof,i,ii

  ! cloud liquid water local variables
  Real(Kind=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  Real(Kind=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  Real(Kind=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  Real(Kind=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
  Real(Kind=jprb) :: z34_dif_k, z45_dif_k, z1_sq_k, z2_sq_k, z1_div_k, z2_div_k
  Real(Kind=jprb) :: z1_den_k, z2_den_k, zastar_k, z1_prod_k, z2_prod_k, z3_prod_k, z4_prod_k
  Real(Kind=jprb) :: zbstar_k, zbstar_sq_k, za2star_k, za2star_sq_k, zdiv_k, zgstar_k
  Real(Kind=jprb) :: z1f_sq_z1_sq_k, z2f_sq_z2_sq_k
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_K',0_jpim,ZHOOK_HANDLE)
  !----------------------------------------
  !2.Assemble layer optical depths
  !----------------------------------------
  ! note that optical depth in the calculations is negative

  opticaldepth_k(:,:) = 0.0_JPRB

  Do j = 1, nchannels
    Do lev = nlevels, 2, -1
      opdp_path_k % atm_layer(lev-1,j) = opdp_path_k % atm_layer(lev-1,j) &
                                    & + opdp_path_k % atm_layer(lev,j)
      opticaldepth_k(lev,j) = opticaldepth_k(lev,j)  + opdp_path_k % atm_layer(lev,j)
      opdp_path_k % atm_layer(lev,j) = 0.0_JPRB
    End Do
    opticaldepth_k(1,j) = opticaldepth_k(1,j) + opdp_path_k % atm_layer(1,j)
  End Do

  Where( opdp_ref(:,:) > 0.0_JPRB )
     opticaldepth_k = 0.0_JPRB
  End Where

  !--------------------
  !1.9 add liquid water (MW only)
  !--------------------
  If ( coef % id_sensor == sensor_id_mw ) Then
     Do j = 1, nchannels
        chan = channels(j)
        prof = lprofiles(j)
        debye_prof    => aux(prof) % debye_prof
        debye_prof_k => aux_k(j) % debye_prof
        If( predictors % ncloud >= 1 ) Then
!cdir nodep
           Do lev = coef % mwcldtop, nlevels

              ! Repeat direct code
              zf           = coef % frequency_ghz(chan)
              zf_sq        = zf*zf
              z1_sq        = debye_prof(1,lev) * debye_prof(1,lev)
              z2_sq        = debye_prof(2,lev) * debye_prof(2,lev)
              z34_dif      = debye_prof(3,lev) - debye_prof(4,lev)
              z45_dif      = debye_prof(4,lev) - debye_prof(5,lev)
              z1f_sq_z1_sq = zf_sq + z1_sq
              z2f_sq_z2_sq = zf_sq + z2_sq
              z1_div       = 1.0_JPRB / z1f_sq_z1_sq
              z2_div       = 1.0_JPRB / z2f_sq_z2_sq
              z1_den       = z34_dif * z1_div
              z2_den       = z45_dif * z2_div
              zastar       = debye_prof(3,lev) - zf_sq * (z1_den + z2_den)
              z1_prod      = z34_dif * debye_prof(1,lev)
              z2_prod      = z1_prod * z1_div
              z3_prod      = z45_dif * debye_prof(2,lev)
              z4_prod      = z3_prod * z2_div
              zbstar       = -zf * (z2_prod + z4_prod)
              zbstar_sq    = zbstar * zbstar
              za2star      = zastar + 2.0_JPRB
              za2star_sq   = za2star * za2star
              zdiv         = za2star_sq + zbstar_sq
              zgstar       = -3.0_JPRB * zbstar / zdiv

              ! Now compute Adjoint code
              !opticaldepth_k(lev,j)= opticaldepth_k(lev,j)
              zgstar_k = opticaldepth_k(lev,j) *&
                     & (-1.5_JPRB * zf * predictors % clw(lev,prof)) 
              predictors_k % clw(lev,j) = predictors_k % clw(lev,j) +&
                     & opticaldepth_k(lev,j) * (-1.5_JPRB * zf * zgstar) 

              zbstar_k = -3.0_JPRB * zgstar_k / zdiv
              zdiv_k   =  3.0_JPRB * zgstar_k * zbstar / (zdiv*zdiv)
              !zgstar_k =  0.

              za2star_sq_k = zdiv_k
              zbstar_sq_k  = zdiv_k
              !zdiv_k       = 0.

              za2star_k    = 2.0_JPRB * za2star * za2star_sq_k
              !za2star_sq_k = 0.

              zastar_k     = za2star_k
              !za2star_k    = 0.

              zbstar_k     = zbstar_k + 2.0_JPRB * zbstar * zbstar_sq_k
              !zbstar_sq_k  = 0.

              z2_prod_k    = -zf * zbstar_k
              z4_prod_k    = -zf * zbstar_k
              !zbstar_k     = 0.

              z3_prod_k    = z2_div  * z4_prod_k
              z2_div_k     = z3_prod * z4_prod_k
              !z4_prod_k    = 0.

              z45_dif_k           = debye_prof(2,lev)             * z3_prod_k
              debye_prof_k(2,lev) = debye_prof_k(2,lev) + z45_dif* z3_prod_k
              !z3_prod_k           = 0.

              z1_prod_k    = z1_div  * z2_prod_k
              z1_div_k     = z1_prod * z2_prod_k
              !z2_prod_k    = 0.

              z34_dif_k           = debye_prof(1,lev)              * z1_prod_k
              debye_prof_k(1,lev) = debye_prof_k(1,lev) + z34_dif * z1_prod_k
              !z1_prod_k           = 0.

              debye_prof_k(3,lev) = debye_prof_k(3,lev) + zastar_k
              z1_den_k            =              -zf_sq  * zastar_k
              z2_den_k            =              -zf_sq  * zastar_k
              !zastar_k            = 0.

              z2_div_k     = z2_div_k  + z45_dif * z2_den_k
              z45_dif_k    = z45_dif_k + z2_div  * z2_den_k
              !z2_den_k     = 0.

              z1_div_k     = z1_div_k  + z34_dif * z1_den_k
              z34_dif_k    = z34_dif_k + z1_div  * z1_den_k
              !z1_den_k     = 0.

              z2f_sq_z2_sq_k = -z2_div_k / (z2f_sq_z2_sq * z2f_sq_z2_sq)
              !z2_div_k       = 0.

              z1f_sq_z1_sq_k = -z1_div_k / (z1f_sq_z1_sq * z1f_sq_z1_sq)
              !z1_div_k       = 0.

              z2_sq_k        = z2f_sq_z2_sq_k
              !z2f_sq_z2_sq_k = 0.

              z1_sq_k        = z1f_sq_z1_sq_k
              !z1f_sq_z1_sq_k = 0.

              debye_prof_k(4,lev) = debye_prof_k(4,lev) + z45_dif_k
              debye_prof_k(5,lev) = debye_prof_k(5,lev) - z45_dif_k
              !z45_dif_k           = 0.

              debye_prof_k(3,lev) = debye_prof_k(3,lev) + z34_dif_k
              debye_prof_k(4,lev) = debye_prof_k(4,lev) - z34_dif_k
              !z34_dif_k           = 0.

              debye_prof_k(2,lev) = debye_prof_k(2,lev) + z2_sq_k *&
                     & 2.0_JPRB * debye_prof(2,lev) 
              !z2_sq_k             = 0.

              debye_prof_k(1,lev) = debye_prof_k(1,lev) + z1_sq_k *&
                     & 2.0_JPRB * debye_prof(1,lev) 
              !z1_sq_k             = 0.

           End Do
        Endif
     End Do
  End If

  !-----------
  !1.8 add CH4
  !-----------

  If ( coef%nch4 > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
!cdir nodep
        Do lev=nlevels, 1, -1
           predictors_k % ch4(:,lev,j) =&
                     & predictors_k % ch4(:,lev,j) +&
                     & coef%ch4(lev,chan,:) * opticaldepth_k(lev,j) 
        End Do
     End Do
  End If

  !-----------
  !1.7 add CO
  !-----------

  If ( coef%nco > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
!cdir nodep
        Do lev=nlevels, 1, -1
           predictors_k % co(:,lev,j) =&
                     & predictors_k % co(:,lev,j) +&
                     & coef%co(lev,chan,:) * opticaldepth_k(lev,j) 
        End Do
     End Do
  End If

  !-----------
  !1.6 add N2O
  !-----------

  If ( coef%nn2o > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
!cdir nodep
        Do lev=nlevels, 1, -1
           predictors_k % n2o(:,lev,j) =&
                     & predictors_k % n2o(:,lev,j) +&
                     & coef%n2o(lev,chan,:) * opticaldepth_k(lev,j) 
        End Do
     End Do
  End If

  !-----------
  !1.5 add CO2
  !-----------

  If ( coef%nco2 > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
!cdir nodep
        Do lev=nlevels, 1, -1
           predictors_k % co2(:,lev,j) =&
                     & predictors_k % co2(:,lev,j) +&
                     & coef%co2(lev,chan,:) * opticaldepth_k(lev,j) 
        End Do
     End Do
  End If

  !------------------------------
  !1.4 add Water Vapour Continuum
  !------------------------------

  If ( coef%nwvcont > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        Do lev=nlevels, 1, -1
           predictors_k % wvcont(:,lev,j) =&
                     & predictors_k % wvcont(:,lev,j) +&
                     & coef%wvcont(lev,chan,:) * opticaldepth_k(lev,j) 
        End Do
     End Do
  End If

  !-------------
  !1.3 add ozone
  !-------------

  Do j = 1, nchannels
     chan = channels(j)
     If ( coef%nozone > 0 ) Then
        If ( coef%nozone == 11 ) Then
!cdir nodep
             Do lev=nlevels, 1, -1
               predictors_k % ozone(1,lev,j) =&
                       & predictors_k % ozone(1,lev,j) +&
                       & coef%ozone(lev,chan,1) * opticaldepth_k(lev,j)
                predictors_k % ozone(2,lev,j) =&
                       & predictors_k % ozone(2,lev,j) +&
                       & coef%ozone(lev,chan,2) * opticaldepth_k(lev,j)
                predictors_k % ozone(3,lev,j) =&
                       & predictors_k % ozone(3,lev,j) +&
                       & coef%ozone(lev,chan,3) * opticaldepth_k(lev,j)
                predictors_k % ozone(4,lev,j) =&
                       & predictors_k % ozone(4,lev,j) +&
                       & coef%ozone(lev,chan,4) * opticaldepth_k(lev,j)
                predictors_k % ozone(5,lev,j) =&
                       & predictors_k % ozone(5,lev,j) +&
                       & coef%ozone(lev,chan,5) * opticaldepth_k(lev,j)
                predictors_k % ozone(6,lev,j) =&
                       & predictors_k % ozone(6,lev,j) +&
                       & coef%ozone(lev,chan,6) * opticaldepth_k(lev,j)
                predictors_k % ozone(7,lev,j) =&
                       & predictors_k % ozone(7,lev,j) +&
                       & coef%ozone(lev,chan,7) * opticaldepth_k(lev,j)
                predictors_k % ozone(8,lev,j) =&
                       & predictors_k % ozone(8,lev,j) +&
                       & coef%ozone(lev,chan,8) * opticaldepth_k(lev,j)
                predictors_k % ozone(9,lev,j) =&
                       & predictors_k % ozone(9,lev,j) +&
                       & coef%ozone(lev,chan,9) * opticaldepth_k(lev,j)
                predictors_k % ozone(10,lev,j) =&
                       & predictors_k % ozone(10,lev,j) +&
                       & coef%ozone(lev,chan,10) * opticaldepth_k(lev,j)
                predictors_k % ozone(11,lev,j) =&
                       & predictors_k % ozone(11,lev,j) +&
                       & coef%ozone(lev,chan,11) * opticaldepth_k(lev,j)

              End Do
        Else
           Do ii=1,coef%nozone
             Do lev=nlevels, 1, -1
                predictors_k % ozone(ii,lev,j) =&
                       & predictors_k % ozone(ii,lev,j) +&
                       & coef%ozone(lev,chan,ii) * opticaldepth_k(lev,j)
              End Do
           End Do
        End If
     End If
  End Do
  !--------------------
  !1.2 add water vapour
  !--------------------
  Do j = 1, nchannels
     chan = channels(j)
     If (coef%nwater == 15) then
!cdir nodep
        Do lev=nlevels, 1, -1
           predictors_k % watervapour(1,lev,j) =&
                    & predictors_k % watervapour(1,lev,j) +   &
                    & coef%watervapour(lev,chan,1) * opticaldepth_k(lev,j)
           predictors_k % watervapour(2,lev,j) =&
                    & predictors_k % watervapour(2,lev,j) +   &
                    & coef%watervapour(lev,chan,2) * opticaldepth_k(lev,j)
           predictors_k % watervapour(3,lev,j) =&
                    & predictors_k % watervapour(3,lev,j) +   &
                    & coef%watervapour(lev,chan,3) * opticaldepth_k(lev,j)
           predictors_k % watervapour(4,lev,j) =&
                    & predictors_k % watervapour(4,lev,j) +   &
                    & coef%watervapour(lev,chan,4) * opticaldepth_k(lev,j)
           predictors_k % watervapour(5,lev,j) =&
                    & predictors_k % watervapour(5,lev,j) +   &
                    & coef%watervapour(lev,chan,5) * opticaldepth_k(lev,j)
           predictors_k % watervapour(6,lev,j) =&
                    & predictors_k % watervapour(6,lev,j) +   &
                    & coef%watervapour(lev,chan,6) * opticaldepth_k(lev,j)
           predictors_k % watervapour(7,lev,j) =&
                    & predictors_k % watervapour(7,lev,j) +   &
                    & coef%watervapour(lev,chan,7) * opticaldepth_k(lev,j)
           predictors_k % watervapour(8,lev,j) =&
                    & predictors_k % watervapour(8,lev,j) +   &
                    & coef%watervapour(lev,chan,8) * opticaldepth_k(lev,j)
           predictors_k % watervapour(9,lev,j) =&
                    & predictors_k % watervapour(9,lev,j) +   &
                    & coef%watervapour(lev,chan,9) * opticaldepth_k(lev,j)
           predictors_k % watervapour(10,lev,j) =&
                    & predictors_k % watervapour(10,lev,j) +   &
                    & coef%watervapour(lev,chan,10) * opticaldepth_k(lev,j)
           predictors_k % watervapour(11,lev,j) =&
                    & predictors_k % watervapour(11,lev,j) +   &
                    & coef%watervapour(lev,chan,11) * opticaldepth_k(lev,j)
           predictors_k % watervapour(12,lev,j) =&
                    & predictors_k % watervapour(12,lev,j) +   &
                    & coef%watervapour(lev,chan,12) * opticaldepth_k(lev,j)
           predictors_k % watervapour(13,lev,j) =&
                    & predictors_k % watervapour(13,lev,j) +   &
                    & coef%watervapour(lev,chan,13) * opticaldepth_k(lev,j)
           predictors_k % watervapour(14,lev,j) =&
                    & predictors_k % watervapour(14,lev,j) +   &
                    & coef%watervapour(lev,chan,14) * opticaldepth_k(lev,j)
           predictors_k % watervapour(15,lev,j) =&
                    & predictors_k % watervapour(15,lev,j) +   &
                    & coef%watervapour(lev,chan,15) * opticaldepth_k(lev,j)
        End Do
     Else
        Do ii=1,coef%nwater
          Do lev=nlevels, 1, -1
            predictors_k % watervapour(ii,lev,j) =&
                     & predictors_k % watervapour(ii,lev,j) +   &
                     & coef%watervapour(lev,chan,ii) * opticaldepth_k(lev,j)
          End Do
        End Do
     End if
  End Do

  !--------------------------
  !1.1 start with mixed gases
  !--------------------------

  Do j = 1, nchannels
     chan = channels(j)
     If (coef%nmixed == 10)then
!cdir nodep
        Do lev=nlevels, 1, -1
	   predictors_k % mixedgas(1,lev,j) =&
                    & predictors_k % mixedgas(1,lev,j) +&
                    & coef%mixedgas(lev,chan,1) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(2,lev,j) =&
                    & predictors_k % mixedgas(2,lev,j) +&
                    & coef%mixedgas(lev,chan,2) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(3,lev,j) =&
                    & predictors_k % mixedgas(3,lev,j) +&
                    & coef%mixedgas(lev,chan,3) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(4,lev,j) =&
                    & predictors_k % mixedgas(4,lev,j) +&
                    & coef%mixedgas(lev,chan,4) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(5,lev,j) =&
                    & predictors_k % mixedgas(5,lev,j) +&
                    & coef%mixedgas(lev,chan,5) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(6,lev,j) =&
                    & predictors_k % mixedgas(6,lev,j) +&
                    & coef%mixedgas(lev,chan,6) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(7,lev,j) =&
                    & predictors_k % mixedgas(7,lev,j) +&
                    & coef%mixedgas(lev,chan,7) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(8,lev,j) =&
                    & predictors_k % mixedgas(8,lev,j) +&
                    & coef%mixedgas(lev,chan,8) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(9,lev,j) =&
                    & predictors_k % mixedgas(9,lev,j) +&
                    & coef%mixedgas(lev,chan,9) * opticaldepth_k(lev,j)
           predictors_k % mixedgas(10,lev,j) =&
                    & predictors_k % mixedgas(10,lev,j) +&
                    & coef%mixedgas(lev,chan,10) * opticaldepth_k(lev,j)
        End Do
     Else
       Do ii=1,coef%nmixed
         Do lev=nlevels, 1, -1
          predictors_k % mixedgas(ii,lev,j) =&
                   & predictors_k % mixedgas(ii,lev,j) +&
                   & coef%mixedgas(lev,chan,ii) * opticaldepth_k(lev,j)
         End Do
       End Do
     End if
  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_opdep_k
