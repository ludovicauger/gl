Subroutine rttov_opdep_9_solar_tl( &
      & nchannels,                   &! in
      & nprofiles,                   &! in
      & nlevels,                     &! in
      & channels,                    &! in
      & lprofiles,                   &! in
      & profiles,                    &! in
      & predictors,                  &! in
      & predictors_tl,               &! in
      & aux,                         &! in
      & aux_tl,                      &! in
      & coef,                        &! in
      & opdp_path,                   &! inout
      & opdp_path_tl,                &! inout
      & opdpsun_ref)                     ! inout
  ! Description:
  ! Tangent linear of rttov_transmit
  !  To calculate optical depths for a number of channels
  !  and profiles from every pressure level to space.
  ! To interpolate optical depths on to levels of radiative transfer model
  ! (which, at present, entails only surface transmittance, as
  ! other optical depths are on *rt* levels) and to convert
  ! optical depths to transmittances.
  !
  ! Code based on OPDEPTL and RTTAUTL from previous versions of RTTOV
  ! Only one profile per call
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
  !            --       New routine based on rttov_transmit_tl.F90.
  !                     Variable trace gases, CO2, N2O,CO and CH4
  !                     have been introduced for AIRS and IASI
  !  1.1    06/02/2007  Modified to remove polarisation (R Saunders)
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
        & opdp_path_Type  ,&
        & profile_aux,    &
        & profile_Type  

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: nlevels
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Type(predictors_Type), Intent(in)    :: predictors
  Type(predictors_Type), Intent(in)    :: predictors_tl
  Type(opdp_path_Type),  Intent(inout) :: opdp_path
  Type(opdp_path_Type),  Intent(inout) :: opdp_path_tl
  Type(rttov_coef)     , Intent(in)    :: coef
  Type(profile_aux)   ,  Intent(in)    :: aux( nprofiles )
  Type(profile_aux)   ,  Intent(in)    :: aux_tl( nprofiles )
  Type(profile_Type),    Intent(in)    :: profiles(nprofiles)
  Real(Kind=jprb), Intent(in) :: opdpsun_ref(nlevels,nchannels)

!INTF

  !local variables:
  Real(Kind=jprb) :: opticaldepth_tl(nlevels,nchannels)
  Real(Kind=jprb) :: chanx

  Real(Kind=jprb),  Pointer :: debye_prof(:,:)
  Real(Kind=jprb),  Pointer :: debye_prof_tl(:,:)
  Integer(Kind=jpim) :: lev,chan,j,i
  Integer(Kind=jpim) :: prof

  ! cloud liquid water local variables
  Real(Kind=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  Real(Kind=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  Real(Kind=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  Real(Kind=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
  Real(Kind=jprb) :: z34_dif_tl, z45_dif_tl, z1_sq_tl, z2_sq_tl, z1_div_tl, z2_div_tl
  Real(Kind=jprb) :: z1_den_tl, z2_den_tl, zastar_tl, z1_prod_tl, z2_prod_tl, z3_prod_tl, z4_prod_tl
  Real(Kind=jprb) :: zbstar_tl, zbstar_sq_tl, za2star_tl, za2star_sq_tl, zdiv_tl, zgstar_tl
  Real(Kind=jprb) :: z1f_sq_z1_sq_tl, z2f_sq_z2_sq_tl
  Integer(Kind=jpim) :: ii,ist,levsurf
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------

  !-----------------------------------------
  !1. calculate layer gaseous optical depths
  !-----------------------------------------

  !--------------------------
  !1.1 start with mixed gases
  !--------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_TL',0_jpim,ZHOOK_HANDLE)
  Do j = 1,  nchannels
     chan = channels(j)
     prof = lprofiles(j)
     chanx= coef%ff_cwn(chan)
     if(profiles(prof)%addsolar)then
     if(coef%ss_val_chn(chan)==1)then
       Do lev=1,nlevels
         opticaldepth_tl(lev,j)=  &
           & coef%mixedgas(lev,chan,1) * predictors_tl % mixedgas_sun(1,lev,prof)  
         Do ii=2,8
          opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
            & coef%mixedgas(lev,chan,ii) * predictors_tl % mixedgas_sun(ii,lev,prof)  
         End Do
         opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
           & coef%mixedgas(lev,chan,9) * predictors_tl % mixedgas_sun(9,lev,prof) 
         opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
           & coef%mixedgas(lev,chan,10) * predictors_tl % mixedgas_sun(10,lev,prof) 
       End Do
     endif
     endif
  End Do

  !--------------------
  !1.2 add water vapour
  !--------------------

  Do j = 1,  nchannels
     chan = channels(j)
     chanx= coef%ff_cwn(chan)
     prof = lprofiles(j)
     if(profiles(prof)%addsolar)then
     if(coef%ss_val_chn(chan)==1)then
       if(chanx>=2000.and.chanx<=2295)then
         Do lev=1,nlevels
           Do ii=1,13
            opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
              & coef%watervapour(lev,chan,ii) * predictors_tl % watervapour_sun(ii,lev,prof) 
           End Do
           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                         + &
           & coef%watervapour(lev,chan,14)*predictors_tl % co2_sun(1,lev,prof) 
           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                         + &
           & coef%watervapour(lev,chan,15)*predictors_tl % co_sun(1,lev,prof) 
         End Do
       else if(chanx>=2295.25.and.chanx<=2359.75)then
         Do lev=1,nlevels
           Do ii=1,9
            opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                              + &
            & coef%watervapour(lev,chan,ii) * predictors_tl % watervapour_sun(ii,lev,prof) 
           End Do
           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,10)*predictors_tl % watervapour_sun(14,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,11)*predictors_tl % watervapour_sun(11,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,12)*predictors_tl % watervapour_sun(12,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,13)*predictors_tl % watervapour_sun(13,lev,prof) 

         End Do

       else 

         Do lev=1,nlevels
           Do ii=1,9
             opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                              + &
             & coef%watervapour(lev,chan,ii) * predictors_tl % watervapour_sun(ii,lev,prof) 
           End Do

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,10)*predictors_tl % watervapour_sun(14,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,11)*predictors_tl % watervapour_sun(11,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,12)*predictors_tl % watervapour_sun(12,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,13)*predictors_tl % watervapour_sun(15,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,14)*1.25*predictors % ch4_sun(1,lev,prof)**0.25*      &
                                             & predictors_tl % ch4_sun(1,lev,prof)  

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,15)*predictors_tl % ch4_sun(1,lev,prof)*0.25        * &
                 & predictors % ch4_sun(1,lev,prof)**(-0.75)*predictors % ch4_sun(3,lev,prof) 

           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                               + &
           & coef%watervapour(lev,chan,15)*predictors % ch4_sun(1,lev,prof)**0.25          * &
                                         & predictors_tl % ch4_sun(3,lev,prof)  
         enddo
       endif
     endif
     endif
  End Do

  !-------------
  !1.3 add ozone
  !-------------

  If ( coef%nozone > 0 ) Then
     Do j = 1,  nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)

        if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
           Do lev=1,nlevels
            Do ii=1,13
              opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
              & coef%ozone(lev,chan,ii) * predictors_tl % ozone_sun(ii,lev,prof) 
            Enddo
          End Do

        endif
        endif
     End Do
  End If

  !------------------------------
  !1.4 add Water Vapour Continuum
  !------------------------------

  If ( coef%nwvcont > 0 ) Then
     Do j = 1,  nchannels
        chan = channels(j)
        prof = lprofiles(j)

        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            Do lev=1,nlevels
              Do ii=1,coef % nwvcont
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                  & coef%wvcont(lev,chan,ii) * predictors_tl % wvcont_sun(ii,lev,prof) 
              End Do
            End Do
          Endif
        endif
     End Do
  End If

  !-----------
  !1.5 add CO2
  !-----------

  If ( coef%nco2 > 0 ) Then
     Do j = 1,  nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)

        if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then

          if(chanx>=2000.and.chanx<=2295)then
  
            Do lev=1,nlevels
              Do ii=1,14
               opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                    & coef%co2(lev,chan,ii) * predictors_tl % co2_sun(ii,lev,prof) 
              End Do
            End Do

          else

            Do lev=1,nlevels
              Do ii=1,7
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                   & coef%co2(lev,chan,ii) * predictors_tl % co2_sun(ii,lev,prof) 
              End Do
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                       & coef%co2(lev,chan,8) * predictors_tl % co2_sun(9,lev,prof) 
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                       & coef%co2(lev,chan,9) * predictors_tl % co2_sun(10,lev,prof) 
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                       & coef%co2(lev,chan,10) * predictors_tl % co2_sun(11,lev,prof) 
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                       & coef%co2(lev,chan,11) * predictors_tl % co2_sun(12,lev,prof) 
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                       & coef%co2(lev,chan,12) * predictors_tl % co2_sun(13,lev,prof) 
                opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                       & coef%co2(lev,chan,13) * predictors_tl % co2_sun(14,lev,prof) 

            End Do
          endif
        endif
        endif
     End Do
  End If

  !-----------
  !1.6 add N2O
  !-----------

  If ( coef%nn2o > 0 ) Then
     Do j = 1,  nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)

        if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then

          if(chanx>=2000.and.chanx<=2295)then
            Do lev=1,nlevels
              Do ii=1,10
               opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                     & coef%n2o(lev,chan,ii) * predictors_tl % n2o_sun(ii,lev,prof) 
              End Do

              opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                           + &
                 & coef%n2o(lev,chan,11) * predictors_tl % co_sun(1,lev,prof) 

              opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                           +&
              & coef%n2o(lev,chan,12) *predictors_tl % co_sun(1,lev,prof)    *   &
                 & 3*predictors % co_sun(1,lev,prof)**2 /predictors % co_sun(8,lev,prof) 

              opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                           - &
               & coef%n2o(lev,chan,12) *predictors_tl % co_sun(8,lev,prof)    *   &
                 & predictors % co_sun(1,lev,prof)**3 /predictors % co_sun(8,lev,prof)**2 

              opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                           + &
                 & coef%n2o(lev,chan,13) * predictors_tl % n2o_sun(11,lev,prof) 

              opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j)                           + &
                 & coef%n2o(lev,chan,14) * predictors_tl % n2o_sun(12,lev,prof) 
            End Do

          else

            Do lev=1,nlevels
              Do ii=1,12
               opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                     & coef%n2o(lev,chan,ii) * predictors_tl % n2o_sun(ii,lev,prof) 
              End Do
            End Do

          endif
        endif
        endif
     End Do
  End If

  !-----------
  !1.7 add CO
  !-----------

  If ( coef%nco > 0 ) Then
     Do j = 1,  nchannels
        chan = channels(j)
        chanx= coef%ff_cwn(chan)
        prof = lprofiles(j)

        if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          Do lev=1,nlevels
            Do ii=1,12
             opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                   & coef%co(lev,chan,ii) * predictors_tl % co_sun(ii,lev,prof) 
            End Do
          End Do

        Endif
        Endif
     End Do
  End If

  !-----------
  !1.8 add CH4
  !-----------

  If ( coef%nch4 > 0 ) Then
     Do j = 1,  nchannels
        chan = channels(j)
        prof = lprofiles(j)
        if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
        Do lev=1,nlevels
          Do ii=1,coef % nch4
           opticaldepth_tl(lev,j)= opticaldepth_tl(lev,j) + &
                 & coef%ch4(lev,chan,ii) * predictors_tl % ch4_sun(ii,lev,prof) 
          End Do
        End Do
        Endif
        Endif
     End Do
  End If

  !----------------------------------------
  !2. Assemble layer optical depths
  !----------------------------------------

  ! note that optical depth in the calculations is negative
  ! gamma correction done in rttov_transmit_9_solar

  ! check value is sensible and constrain if necessary.
 do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then
        do i=1,nlevels
          if( opdpsun_ref(i,j) > 0.0_JPRB )then
            opticaldepth_tl(i,j) = 0.0_JPRB
          End if
        enddo
      endif
    endif
  enddo

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          opdp_path_tl % sun_layer(1,j) = opticaldepth_tl(1,j)
          Do lev = 2, nlevels
            opdp_path_tl % sun_layer(lev,j) = opdp_path_tl % sun_layer(lev-1,j) + opticaldepth_tl(lev,j)
          End Do
        Endif
      Endif
  Enddo

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_TL',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_opdep_9_solar_tl
