subroutine rttov_opdep_9_solar_k(   &
      & nchannels,      &! in
      & nprofiles,      &! in
      & nlevels,        &! in
      & channels,       &! in
      & lprofiles,      &! in
      & profiles,       &! in
      & predictors,     &! in
      & predictors_k,   &! inout
      & aux,            &! in
      & aux_k,          &! inout
      & coef,           &! in
      & opdp_path,      &! in
      & opdp_path_k,    &! inout
      & opdpsun_ref)     ! in

! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0    01/06/2005  Marco Matricardi (ECMWF):
!            --       New routine based on rttov_transmit_k.F90.
!                     Variable trace gases, CO2, N2O,CO and CH4
!                     have been introduced for AIRS and IASI
!  2.0    01/07/2006  Marco Matricardi (ECMWF):
!            --       The contribution of aerosols and clouds 
!                     has been added to the total transmission.
!  3.0   06/02/2007   removed polarisation R Saunders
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

  Use rttov_types, Only :   &
        & rttov_coef     ,  &
        & predictors_Type,  &
        & opdp_path_Type ,  &
        & profile_aux,      &
        & profile_type

  Use parkind1, Only : jpim,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),                Intent(in)    :: nchannels
  Integer(Kind=jpim),                Intent(in)    :: nprofiles
  Integer(Kind=jpim),                Intent(in)    :: nlevels
  Integer(Kind=jpim),                Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),                Intent(in)    :: lprofiles(nchannels)
  Type(predictors_Type),             Intent(in)    :: predictors
  Type(predictors_Type),             Intent(inout) :: predictors_k
  Type(opdp_path_Type),              Intent(inout) :: opdp_path
  Type(opdp_path_Type),              Intent(inout) :: opdp_path_k
  Type(rttov_coef),                  Intent(in)    :: coef
  Type(profile_aux),                 Intent(in)    :: aux( nprofiles )
  Type(profile_aux),                 Intent(inout) :: aux_k( nchannels )
  Type(profile_Type),                Intent(in)    :: profiles(nprofiles)
  Real(Kind=jprb), Intent(in) :: opdpsun_ref(nlevels,nchannels)


!INTF

  !local variables:
  Real(Kind=jprb) :: opticaldepth_k(nlevels,nchannels)
  Real(Kind=jprb) :: chanx 
  Real(Kind=jprb),  Pointer :: debye_prof(:,:)
  Real(Kind=jprb),  Pointer :: debye_prof_k(:,:)
  Integer(Kind=jpim) :: lev,chan,i,j,ii,ist
  Integer(Kind=jpim) :: prof,levsurf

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

  !---------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_K',0_jpim,ZHOOK_HANDLE)

  !----------------------------------------
  !2.Assemble layer optical depths
  !----------------------------------------
  ! note that optical depth in the calculations is negative

  opticaldepth_k(:,:) = 0._JPRB


  do j=1, nchannels
    chan = channels(j)
    prof = lprofiles(j)
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then
           Do lev = nlevels, 2, -1
             opdp_path_k % sun_layer(lev-1,j) = opdp_path_k % sun_layer(lev-1,j) &
                                             & + opdp_path_k % sun_layer(lev,j)
             opticaldepth_k(lev,j) = opticaldepth_k(lev,j)  + opdp_path_k % sun_layer(lev,j)
             opdp_path_k % sun_layer(lev,j) = 0.0_JPRB
           End Do
           opticaldepth_k(1,j) = opticaldepth_k(1,j) + opdp_path_k % sun_layer(1,j)
      Endif
    Endif
  Enddo

  do j=1, nchannels
    chan = channels(j)
    prof = lprofiles(j)
    if(profiles(prof)%addsolar)then 
      if(coef%ss_val_chn(chan)==1)then
        do i=1,nlevels
          if( opdpsun_ref(i,j) > 0.0_JPRB )then
            opticaldepth_k(i,j) = 0.0_JPRB
          endif
        enddo
      endif
    endif
  enddo

  !---------------------------------------------------------------------------------------
  !1.8 add CH4
  !---------------------------------------------------------------------------------------

  If ( coef%nch4 > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=nlevels, 1, -1
              predictors_k % ch4_sun(:,lev,j) =&
                     & predictors_k % ch4_sun(:,lev,j) +&
                     & coef%ch4(lev,chan,:) * opticaldepth_k(lev,j)  
            End Do
         End if
       Endif
     End Do
  End If

  !---------------------------------------------------------------------------------------
  !1.7 add CO
  !---------------------------------------------------------------------------------------

  If ( coef%nco > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)  
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=nlevels, 1, -1
              predictors_k % co_sun(1:12,lev,j) =&
                     & predictors_k % co_sun(1:12,lev,j) +&
                     & coef%co(lev,chan,1:12) * opticaldepth_k(lev,j) 
            End Do
          End if
        End if
     End Do
  End If

  !---------------------------------------------------------------------------------------
  !1.6 add N2O
  !---------------------------------------------------------------------------------------

  If ( coef%nn2o > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)  
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then 
          if(coef%ss_val_chn(chan)==1)then

            if(chanx>=2000.and.chanx<=2295)then
              Do lev=nlevels, 1, -1
                predictors_k % n2o_sun(12,lev,j)=                                     &
                & predictors_k % n2o_sun(12,lev,j)                                    + &
                & coef%n2o(lev,chan,14) *opticaldepth_k(lev,j) 

                predictors_k % n2o_sun(11,lev,j)=                                     &
                & predictors_k % n2o_sun(11,lev,j)                                    + &
                & coef%n2o(lev,chan,13) *opticaldepth_k(lev,j) 

                predictors_k % co_sun(8,lev,j)   =                                    &
                & predictors_k % co_sun(8,lev,j)                                      - &
                & coef%n2o(lev,chan,12)*opticaldepth_k(lev,j)                            * &
                & predictors % co_sun(1,lev,prof)**3                                  / &
                & predictors % co_sun(8,lev,prof)**2 

                predictors_k % co_sun(1,lev,j)=                                       &
                & predictors_k % co_sun(1,lev,j)                                      + &
                & coef%n2o(lev,chan,12)*opticaldepth_k(lev,j)*3                          * &
                & predictors % co_sun(1,lev,prof)**2                                  / &
                & predictors % co_sun(8,lev,prof) 

                predictors_k % co_sun(1,lev,j)   =                                    &
                & predictors_k % co_sun(1,lev,j)                                      + &
                & opticaldepth_k(lev,j)*coef%n2o(lev,chan,11) 

                predictors_k % n2o_sun(1:10,lev,j) =                                  &
                & predictors_k % n2o_sun(1:10,lev,j)                                  + &
                & coef%n2o(lev,chan,1:10) * opticaldepth_k(lev,j) 
              End do
            else
              Do lev=nlevels, 1, -1

                predictors_k % n2o_sun(1:12,lev,j) =                                    &
                     & predictors_k % n2o_sun(1:12,lev,j)                               + &
                      & coef%n2o(lev,chan,1:12) * opticaldepth_k(lev,j) 

              End Do
            endif
         End if
       End if
     End Do
  End If

  !---------------------------------------------------------------------------------------
  !1.5 add CO2
  !---------------------------------------------------------------------------------------

  If ( coef%nco2 > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then 
          if(coef%ss_val_chn(chan)==1)then
            if(chanx>=2000.and.chanx<=2295)then

              Do lev=nlevels, 1, -1

                predictors_k % co2_sun(1:14,lev,j) =&
                     & predictors_k % co2_sun(1:14,lev,j) +&
                     & coef%co2(lev,chan,1:14) * opticaldepth_k(lev,j) 
              End do

            else
              Do lev=nlevels, 1, -1

                predictors_k % co2_sun(14,lev,j)=                                     &
                & predictors_k % co2_sun(14,lev,j)                                    + &
                & coef%co2(lev,chan,13) *opticaldepth_k(lev,j) 

                predictors_k % co2_sun(13,lev,j)=                                     &
                & predictors_k % co2_sun(13,lev,j)                                    + &
                & coef%co2(lev,chan,12)*opticaldepth_k(lev,j) 

                predictors_k % co2_sun(12,lev,j)  =                                   &
                & predictors_k % co2_sun(12,lev,j)                                    + &
                & coef%co2(lev,chan,11) *opticaldepth_k(lev,j) 

                predictors_k % co2_sun(11,lev,j)  =                                   &
                & predictors_k % co2_sun(11,lev,j)                                    + &
                & coef%co2(lev,chan,10) *opticaldepth_k(lev,j) 

                predictors_k % co2_sun(10,lev,j) =                                    &
                & predictors_k % co2_sun(10,lev,j)                                    + &
                & coef%co2(lev,chan,9) * opticaldepth_k(lev,j) 

                predictors_k % co2_sun(9,lev,j) =                                     &
                & predictors_k % co2_sun(9,lev,j)                                     + &
                & coef%co2(lev,chan,8) *opticaldepth_k(lev,j) 


                predictors_k % co2_sun(1:7,lev,j) =                                   &
                & predictors_k % co2_sun(1:7,lev,j)                                   + &
                & coef%co2(lev,chan,1:7) * opticaldepth_k(lev,j) 

              End Do
            endif
          endif
        End if
     End Do
  End If

  !---------------------------------------------------------------------------------------
  !1.4 add Water Vapour Continuum
  !---------------------------------------------------------------------------------------

  If ( coef%nwvcont > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=nlevels, 1, -1
              predictors_k % wvcont_sun(:,lev,j) =&
                     & predictors_k % wvcont_sun(:,lev,j) +&
                     & coef%wvcont(lev,chan,:) * opticaldepth_k(lev,j)  
           End Do
         End If
       End If
     End Do
  End If

  !---------------------------------------------------------------------------------------
  !1.3 add ozone
  !---------------------------------------------------------------------------------------

  If ( coef%nozone > 0 ) Then
     Do j = 1, nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=nlevels, 1, -1
              Do ii=1,13
                predictors_k % ozone_sun(ii,lev,j) =&
                     & predictors_k % ozone_sun(ii,lev,j) +&
                     & coef%ozone(lev,chan,ii) * opticaldepth_k(lev,j) 
              End Do
            End Do
          endif
        endif
     End Do
  End If

  !---------------------------------------------------------------------------------------
  !1.2 add water vapour
  !---------------------------------------------------------------------------------------

  Do j = 1, nchannels
     chan = channels(j)
     chanx= coef%ff_cwn(chan)
     prof = lprofiles(j)
     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then
         if(chanx>=2000.and.chanx<=2295)then
           Do lev=nlevels, 1, -1
             predictors_k % co_sun(1,lev,j)=                                           &
             & predictors_k % co_sun(1,lev,j)                                          + &
             & coef%watervapour(lev,chan,15)*opticaldepth_k(lev,j) 

             predictors_k % co2_sun(1,lev,j)  =                                        &
             & predictors_k % co2_sun(1,lev,j)                                         + &
             & coef%watervapour(lev,chan,14)*opticaldepth_k(lev,j) 

             Do ii=1,13
               predictors_k % watervapour_sun(ii,lev,j) =                              &
                    & predictors_k % watervapour_sun(ii,lev,j)                        + &
                    & coef%watervapour(lev,chan,ii) * opticaldepth_k(lev,j) 
             End Do
           End Do
         else if(chanx>=2295.25.and.chanx<=2359.75)then

           Do lev=nlevels, 1, -1

             predictors_k % watervapour_sun(13,lev,j)  =                               &
             & predictors_k % watervapour_sun(13,lev,j)                                + &
             & coef%watervapour(lev,chan,13)*opticaldepth_k(lev,j) 

             predictors_k % watervapour_sun(12,lev,j)  =                               &
             & predictors_k % watervapour_sun(12,lev,j)                                + &
             & coef%watervapour(lev,chan,12)*opticaldepth_k(lev,j) 

             predictors_k % watervapour_sun(11,lev,j)  =                               &
             & predictors_k % watervapour_sun(11,lev,j)                                +  &
             & coef%watervapour(lev,chan,11)*opticaldepth_k(lev,j) 

             predictors_k % watervapour_sun(14,lev,j)  =                               &
             & predictors_k % watervapour_sun(14,lev,j)                                + &
             & coef%watervapour(lev,chan,10)*opticaldepth_k(lev,j) 


             Do ii=1,9
               predictors_k % watervapour_sun(ii,lev,j) =                              &
                    & predictors_k % watervapour_sun(ii,lev,j)                        + &
                    & coef%watervapour(lev,chan,ii) * opticaldepth_k(lev,j) 
             End Do
           End Do
         else
           Do lev=nlevels, 1, -1

             predictors_k % ch4_sun(3,lev,j)  =                                        &
             & predictors_k % ch4_sun(3,lev,j)                                         + &
             & coef%watervapour(lev,chan,15)*opticaldepth_k(lev,j)                       * &
             & predictors % ch4_sun(1,lev,prof)**0.25 

             predictors_k % ch4_sun(1,lev,j) =                                         &
             & predictors_k % ch4_sun(1,lev,j)                                         + &
             & coef%watervapour(lev,chan,15)*opticaldepth_k(lev,j)*0.25                  * &
             & predictors % ch4_sun(1,lev,prof)**(-0.75)                              * &
             & predictors % ch4_sun(3,lev,prof) 

             predictors_k % ch4_sun(1,lev,j)=                                          &
             & predictors_k % ch4_sun(1,lev,j)                                         + &
             & coef%watervapour(lev,chan,14)*opticaldepth_k(lev,j)*1.25                  * &
             & predictors % ch4_sun(1,lev,prof)**0.25 

             predictors_k % watervapour_sun(15,lev,j)=                                 &
             & predictors_k % watervapour_sun(15,lev,j)                                + &
             & coef%watervapour(lev,chan,13)*opticaldepth_k(lev,j) 

             predictors_k % watervapour_sun(12,lev,j)=                                 &
             & predictors_k % watervapour_sun(12,lev,j)                                + &
             & coef%watervapour(lev,chan,12)*opticaldepth_k(lev,j) 

             predictors_k % watervapour_sun(11,lev,j)  =                               &
             & predictors_k % watervapour_sun(11,lev,j)                                + &
             & coef%watervapour(lev,chan,11)*opticaldepth_k(lev,j) 

             predictors_k % watervapour_sun(14,lev,j)  =                               &
             & predictors_k % watervapour_sun(14,lev,j)                                + &
             & coef%watervapour(lev,chan,10)*opticaldepth_k(lev,j) 

             Do ii=1,9
             predictors_k % watervapour_sun(ii,lev,j) =                                &
                    & predictors_k % watervapour_sun(ii,lev,j)                        + &
                    & coef%watervapour(lev,chan,ii) * opticaldepth_k(lev,j) 
             End Do
           End Do
         endif
       endif
     endif
  End Do

  !---------------------------------------------------------------------------------------
  !1.1 start with mixed gases
  !---------------------------------------------------------------------------------------

  Do j = 1, nchannels
     chan = channels(j)
     chanx= coef%ff_cwn(chan)
     prof = lprofiles(j)
     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then

         Do lev=nlevels, 1, -1
           predictors_k % mixedgas_sun(10,lev,j) =                                    &
           & predictors_k % mixedgas_sun(10,lev,j)                                    + &
           & coef%mixedgas(lev,chan,10)*opticaldepth_k(lev,j) 

           predictors_k % mixedgas_sun(9,lev,j) =                                     &
           & predictors_k % mixedgas_sun(9,lev,j)                                     + &
           & coef%mixedgas(lev,chan,9)*opticaldepth_k(lev,j) 

           Do ii=2,8
             predictors_k % mixedgas_sun(ii,lev,j) =                                  &
             & predictors_k % mixedgas_sun(ii,lev,j)                                  + &
             & coef%mixedgas(lev,chan,ii) * opticaldepth_k(lev,j)  
           End Do

           predictors_k % mixedgas_sun(1,lev,j)=                                       &
           & predictors_k % mixedgas_sun(1,lev,j)                                      + &
           & coef%mixedgas(lev,chan,1) *opticaldepth_k(lev,j) 
         End Do

       endif
     endif

  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_OPDEP_9_SOLAR_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_opdep_9_solar_k
