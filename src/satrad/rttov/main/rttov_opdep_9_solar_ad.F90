Subroutine rttov_opdep_9_solar_ad( &
      & nchannels,       &! in
      & nprofiles,       &! in
      & nlevels,         &! in
      & channels,        &! in
      & lprofiles,       &! in
      & profiles,        &! in   ! for solar switch 
      & predictors,      &! in
      & predictors_ad,   &! inout
      & aux,             &! in
      & aux_ad,          &! inout
      & coef,            &! in
      & opdp_path,       &! inout
      & opdp_path_ad,    &! inout
      & opdpsun_ref)      ! inout
  !
  ! Description:
  ! Adjoint of rttov_transmit_ad
  !  To calculate optical depths for a number of channels
  !  and profiles from every pressure level to space.
  ! To interpolate optical depths on to levels of radiative transfer model
  ! (which, at present, entails only surface transmittance, as
  ! other optical depths are on *rt* levels) and to convert
  ! optical depths to transmittances.
  !
  ! Code based on OPDEPAD and RTTAUAD from previous versions of RTTOV
  ! Only one profile per call
  !
  ! Adjoint variables
  ! input transmission_ad % tau_surf and transmission_ad % tau_layer 
  ! set inside integrate_ad
  !
  ! input/output aux_ad 
  !
  ! output predictors_ad initialised inside rttov_ad (need input
  !    intent for memory allocation in calling routine)
  !
  !
  ! Copyright:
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
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0    01/06/2005  Marco Matricardi (ECMWF):
  !            --       New routine based on rttov_transmit_ad.F90.
  !                     Variable trace gases, CO2, N2O,CO and CH4
  !                     have been introduced for AIRS and IASI
  !  1.1    06/02/2007  Removed polarisation index R Saunders
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Parameters:

  Use rttov_const, Only: &
        & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_types, Only : &
        & rttov_coef     ,&
        & predictors_Type,&
        & opdp_path_Type ,&
        & profile_aux,    &
        & profile_type

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),   Intent(in)    :: nchannels
  Integer(Kind=jpim),   Intent(in)    :: nprofiles
  Integer(Kind=jpim),   Intent(in)    :: nlevels
  Integer(Kind=jpim),   Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),   Intent(in)    :: lprofiles(nchannels)
  Type(predictors_Type), Intent(in)    :: predictors
  Type(predictors_Type), Intent(inout) :: predictors_ad
  Type(opdp_path_Type),  Intent(inout) :: opdp_path
  Type(opdp_path_Type),  Intent(inout) :: opdp_path_ad
  Type(rttov_coef)     , Intent(in)    :: coef
  Type(profile_aux)   ,  Intent(in)    :: aux( nprofiles )
  Type(profile_aux)   ,  Intent(inout) :: aux_ad( nprofiles )
  Type(profile_Type),    Intent(in)    :: profiles(nprofiles)
  Real(Kind=jprb), Intent(in) :: opdpsun_ref(nlevels,nchannels)

!INTF

  !local variables:
  Real(Kind=jprb) :: opticaldepth_ad(nlevels,nchannels)
  Real(Kind=jprb) :: chanx

  Real(Kind=jprb),  Pointer :: debye_prof(:,:)
  Real(Kind=jprb),  Pointer :: debye_prof_ad(:,:)
  Integer(Kind=jpim) :: lev,chan,i,j,ist,levsurf
  Integer(Kind=jpim) :: prof

  ! cloud liquid water local variables
  Real(Kind=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  Real(Kind=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  Real(Kind=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  Real(Kind=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
  Real(Kind=jprb) :: z34_dif_ad, z45_dif_ad, z1_sq_ad, z2_sq_ad, z1_div_ad, z2_div_ad
  Real(Kind=jprb) :: z1_den_ad, z2_den_ad, zastar_ad, z1_prod_ad, z2_prod_ad, z3_prod_ad, z4_prod_ad
  Real(Kind=jprb) :: zbstar_ad, zbstar_sq_ad, za2star_ad, za2star_sq_ad, zdiv_ad, zgstar_ad
  Real(Kind=jprb) :: z1f_sq_z1_sq_ad, z2f_sq_z2_sq_ad
  Integer(Kind=jpim) :: II
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_AD',0_jpim,ZHOOK_HANDLE)

  !----------------------------------------
  !2.Assemble layer optical depths
  !----------------------------------------
  ! note that optical depth in the calculations is negative

  opticaldepth_ad(:,:) = 0._JPRB

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
           Do lev = nlevels, 2, -1
             opdp_path_ad % sun_layer(lev-1,j) = opdp_path_ad % sun_layer(lev-1,j) &
                                             & + opdp_path_ad % sun_layer(lev,j)
             opticaldepth_ad(lev,j) = opticaldepth_ad(lev,j)  + opdp_path_ad % sun_layer(lev,j)
             opdp_path_ad % sun_layer(lev,j) = 0.0_JPRB
           End Do
           opticaldepth_ad(1,j) = opticaldepth_ad(1,j) + opdp_path_ad % sun_layer(1,j)
        Endif
      Endif
  Enddo

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then
        do i=1,nlevels
          if( opdpsun_ref(i,j) > 0.0_JPRB )then
            opticaldepth_ad(i,j) = 0.0_JPRB
          endif
        enddo
      endif
    endif
  enddo

  !-----------
  !1.8 add CH4
  !----------- 

  If ( coef%nch4 > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=nlevels, 1, -1
              Do ii=1,coef % nch4
                predictors_ad % ch4_sun(ii,lev,prof) =&
                     & predictors_ad % ch4_sun(ii,lev,prof) +&
                     & coef%ch4(lev,chan,ii) * opticaldepth_ad(lev,j) 
              End Do
            End Do
          Endif
        Endif
     End Do
   End if

  !-----------
  !1.7 add CO
  !-----------

  If ( coef%nco > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)

        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then

            Do lev=nlevels, 1, -1

             predictors_ad % co_sun(1:12,lev,prof) =&
                     & predictors_ad % co_sun(1:12,lev,prof) +&
                     & coef%co(lev,chan,1:12) * opticaldepth_ad(lev,j) 
            End do
          Endif
        Endif
     End Do
   End if

  !-----------
  !1.6 add N2O
  !-----------

  If ( coef%nn2o > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)

        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then

            if(chanx>=2000.and.chanx<=2295)then
              Do lev=nlevels, 1, -1

                predictors_ad % n2o_sun(12,lev,prof)=                       &
                & predictors_ad % n2o_sun(12,lev,prof)                      + &
                & coef%n2o(lev,chan,14) *opticaldepth_ad(lev,j) 

                predictors_ad % n2o_sun(11,lev,prof)=                       &
                & predictors_ad % n2o_sun(11,lev,prof)                      + &
                & coef%n2o(lev,chan,13) *opticaldepth_ad(lev,j) 

                predictors_ad % co_sun(8,lev,prof)   =                      &
                & predictors_ad % co_sun(8,lev,prof)                        - &
                & coef%n2o(lev,chan,12)*opticaldepth_ad(lev,j)                 * &
                & predictors % co_sun(1,lev,prof)**3                        / &
                & predictors % co_sun(8,lev,prof)**2 

                predictors_ad % co_sun(1,lev,prof)=                         &
                & predictors_ad % co_sun(1,lev,prof)                        + &
                & coef%n2o(lev,chan,12)*opticaldepth_ad(lev,j)*3               * &
                & predictors % co_sun(1,lev,prof)**2                        / &
                & predictors % co_sun(8,lev,prof) 

                predictors_ad % co_sun(1,lev,prof)   =                      &
                & predictors_ad % co_sun(1,lev,prof)                        + &
                & opticaldepth_ad(lev,j)*coef%n2o(lev,chan,11) 

                predictors_ad % n2o_sun(1:10,lev,prof) =                    &
                & predictors_ad % n2o_sun(1:10,lev,prof)                    + &
                & coef%n2o(lev,chan,1:10) * opticaldepth_ad(lev,j) 
              End Do
            else

              Do lev=nlevels, 1, -1
                predictors_ad % n2o_sun(1:12,lev,prof) =&
                      & predictors_ad % n2o_sun(1:12,lev,prof) +&
                      & coef%n2o(lev,chan,1:12) * opticaldepth_ad(lev,j) 

              End Do
            endif
         Endif
       Endif
     End Do   
   End if

  !-----------
  !1.5 add CO2
  !-----------

  If ( coef%nco2 > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        prof = lprofiles(j)
        chanx= coef%ff_cwn(chan)
      
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then

            if(chanx>=2000.and.chanx<=2295)then

              Do lev=nlevels, 1, -1

                predictors_ad % co2_sun(1:14,lev,prof) =&
                     & predictors_ad % co2_sun(1:14,lev,prof) +&
                     & coef%co2(lev,chan,1:14) * opticaldepth_ad(lev,j) 
              End do
       
            else
              Do lev=nlevels, 1, -1

                predictors_ad % co2_sun(14,lev,prof)=                       &
                & predictors_ad % co2_sun(14,lev,prof)                      + &
                & coef%co2(lev,chan,13) *opticaldepth_ad(lev,j) 

                predictors_ad % co2_sun(13,lev,prof)=                       &
                & predictors_ad % co2_sun(13,lev,prof)                      + &
                & coef%co2(lev,chan,12)*opticaldepth_ad(lev,j) 

                predictors_ad % co2_sun(12,lev,prof)  =                     &
                & predictors_ad % co2_sun(12,lev,prof)                      + &
                & coef%co2(lev,chan,11) *opticaldepth_ad(lev,j) 

                predictors_ad % co2_sun(11,lev,prof)  =                     &
                & predictors_ad % co2_sun(11,lev,prof)                      + &
                & coef%co2(lev,chan,10) *opticaldepth_ad(lev,j) 

                predictors_ad % co2_sun(10,lev,prof) =                      &
                & predictors_ad % co2_sun(10,lev,prof)                      + &
                & coef%co2(lev,chan,9) * opticaldepth_ad(lev,j) 

                predictors_ad % co2_sun(9,lev,prof) =                       &
                & predictors_ad % co2_sun(9,lev,prof)                       + &
                & coef%co2(lev,chan,8) *opticaldepth_ad(lev,j) 

                predictors_ad % co2_sun(1:7,lev,prof) =                     &
                & predictors_ad % co2_sun(1:7,lev,prof)                     + &
                & coef%co2(lev,chan,1:7) * opticaldepth_ad(lev,j) 

              End Do
            endif
          endif
        endif
     End Do
  End If

  !------------------------------
  !1.4 add Water Vapour Continuum
  !------------------------------

  If ( coef%nwvcont > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=nlevels, 1, -1
              predictors_ad % wvcont_sun(:,lev,prof) =&
                     & predictors_ad % wvcont_sun(:,lev,prof) +&
                     & coef%wvcont(lev,chan,:) * opticaldepth_ad(lev,j)  
            End Do
          Endif
        endif
     End Do
  End If

  !-------------
  !1.3 add ozone
  !-------------

  If ( coef%nozone > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=nlevels, 1, -1
              Do ii=1,13
                predictors_ad % ozone_sun(ii,lev,prof) =&
                     & predictors_ad % ozone_sun(ii,lev,prof) +&
                     & coef%ozone(lev,chan,ii) * opticaldepth_ad(lev,j)  
              End Do
            End Do
          endif
        endif
     End Do
  End If

  !--------------------
  !1.2 add water vapour
  !--------------------

  Do j = 1, nchannels
     chan = channels(j)
     chanx= coef%ff_cwn(chan)
     prof = lprofiles(j)
     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then
         if(chanx>=2000.and.chanx<=2295)then
           Do lev=nlevels, 1, -1
             predictors_ad % co_sun(1,lev,prof)=                            &
             & predictors_ad % co_sun(1,lev,prof)                           + &
             & coef%watervapour(lev,chan,15)*opticaldepth_ad(lev,j) 

             predictors_ad % co2_sun(1,lev,prof)  =                         &
             & predictors_ad % co2_sun(1,lev,prof)                          + &
             & coef%watervapour(lev,chan,14)*opticaldepth_ad(lev,j) 

             Do ii=1,13
               predictors_ad % watervapour_sun(ii,lev,prof) =               &
                    & predictors_ad % watervapour_sun(ii,lev,prof)         + &
                    & coef%watervapour(lev,chan,ii) * opticaldepth_ad(lev,j)  
             End Do
           End Do
         else if(chanx>=2295.25.and.chanx<=2359.75)then
 
           Do lev=nlevels, 1, -1

             predictors_ad % watervapour_sun(13,lev,prof)  =                &
             & predictors_ad % watervapour_sun(13,lev,prof)                 + &
             & coef%watervapour(lev,chan,13)*opticaldepth_ad(lev,j) 

             predictors_ad % watervapour_sun(12,lev,prof)  =                &
             & predictors_ad % watervapour_sun(12,lev,prof)                 + &
             & coef%watervapour(lev,chan,12)*opticaldepth_ad(lev,j) 

             predictors_ad % watervapour_sun(11,lev,prof)  =                &
             & predictors_ad % watervapour_sun(11,lev,prof)                 + &
             & coef%watervapour(lev,chan,11)*opticaldepth_ad(lev,j) 

             predictors_ad % watervapour_sun(14,lev,prof)  =                &
             & predictors_ad % watervapour_sun(14,lev,prof)                 + &
             & coef%watervapour(lev,chan,10)*opticaldepth_ad(lev,j) 

             Do ii=1,9
               predictors_ad % watervapour_sun(ii,lev,prof) =               &
                    & predictors_ad % watervapour_sun(ii,lev,prof)         + &
                    & coef%watervapour(lev,chan,ii) * opticaldepth_ad(lev,j) 
             End Do
           End Do
         else
           Do lev=nlevels, 1, -1

             predictors_ad % ch4_sun(3,lev,prof)  =                         &
             & predictors_ad % ch4_sun(3,lev,prof)                          + &
             & coef%watervapour(lev,chan,15)*opticaldepth_ad(lev,j)            * &
             & predictors % ch4_sun(1,lev,prof)**0.25 

             predictors_ad % ch4_sun(1,lev,prof) =                          &
             & predictors_ad % ch4_sun(1,lev,prof)                          + &
             & coef%watervapour(lev,chan,15)*opticaldepth_ad(lev,j)*0.25       * &
             & predictors % ch4_sun(1,lev,prof)**(-0.75)                    * &
             & predictors % ch4_sun(3,lev,prof) 

             predictors_ad % ch4_sun(1,lev,prof)=                           &
             & predictors_ad % ch4_sun(1,lev,prof)                          + &
             & coef%watervapour(lev,chan,14)*opticaldepth_ad(lev,j)*1.25       * &
             & predictors % ch4_sun(1,lev,prof)**0.25 

             predictors_ad % watervapour_sun(15,lev,prof)=                  &
             & predictors_ad % watervapour_sun(15,lev,prof)                 + &
             & coef%watervapour(lev,chan,13)*opticaldepth_ad(lev,j) 

             predictors_ad % watervapour_sun(12,lev,prof)=                  &
             & predictors_ad % watervapour_sun(12,lev,prof)                 + &
             & coef%watervapour(lev,chan,12)*opticaldepth_ad(lev,j) 

             predictors_ad % watervapour_sun(11,lev,prof)  =                &
             & predictors_ad % watervapour_sun(11,lev,prof)                 + &
             & coef%watervapour(lev,chan,11)*opticaldepth_ad(lev,j) 

             predictors_ad % watervapour_sun(14,lev,prof)  =                &
             & predictors_ad % watervapour_sun(14,lev,prof)                 + &
             & coef%watervapour(lev,chan,10)*opticaldepth_ad(lev,j) 

             Do ii=1,9
             predictors_ad % watervapour_sun(ii,lev,prof) =                 &
                    & predictors_ad % watervapour_sun(ii,lev,prof)         + &
                    & coef%watervapour(lev,chan,ii) * opticaldepth_ad(lev,j) 
             End Do
           End Do
         endif
       endif
     endif
  End Do

  !--------------------------
  !1.1 start with mixed gases
  !--------------------------

  Do j = 1, nchannels
     chan = channels(j)
     chanx= coef%ff_cwn(chan)
     prof = lprofiles(j)

     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then

         Do lev=nlevels, 1, -1
           predictors_ad % mixedgas_sun(10,lev,prof) =                       &
           & predictors_ad % mixedgas_sun(10,lev,prof)                       + &
           & coef%mixedgas(lev,chan,10)*opticaldepth_ad(lev,j) 

           predictors_ad % mixedgas_sun(9,lev,prof) =                        &
           & predictors_ad % mixedgas_sun(9,lev,prof)                        + &
           & coef%mixedgas(lev,chan,9)*opticaldepth_ad(lev,j) 

           Do ii=2,8
             predictors_ad % mixedgas_sun(ii,lev,prof) =                     &
             & predictors_ad % mixedgas_sun(ii,lev,prof)                     + &
             & coef%mixedgas(lev,chan,ii) * opticaldepth_ad(lev,j)  
           End Do

           predictors_ad % mixedgas_sun(1,lev,prof)=                          &
           & predictors_ad % mixedgas_sun(1,lev,prof)                         + &
           & coef%mixedgas(lev,chan,1) *opticaldepth_ad(lev,j) 
         End Do

       endif
     endif
  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_AD',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_opdep_9_solar_ad
