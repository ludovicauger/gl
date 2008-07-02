Subroutine rttov_transmit_9_solar_tl( &
      & addaerosl,                   &
      & addclouds,                   &
      & nchannels,                   &! in
      & nprofiles,                   &! in
      & nlevels,                     &! in
      & channels,                    &! in
      & lprofiles,                   &! in
      & profiles,                    &! in   ! for solar switch 
      & aux,                         &! in
      & aux_tl,                      &! in
      & coef,                        &! in
      & raytracing  ,                &! in
      & raytracing_tl  ,             &! in
      & ircld,                       &! in
      & opdp_path,                   &! in
      & opdp_path_tl,                &! in
      & odsun_layer,                 &! in
      & odsun_singlelayer,           &! in
      & od_frac,                     &! in
      & transmission,                &! in
      & transmission_tl ,            &! inout 
      & transmission_scatt_ir_stream,&
      & transmission_scatt_ir_stream_tl, &! inout
      & tausun_ref,                  &! in
      & tausun_ref_surf,             &! in
      & tausun_layer,                &! in
      & tausun_surf)                  ! in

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
        & opdp_path_Type     ,&
        & transmission_Type  ,&
        & transmission_scatt_ir_type       ,   &
        & profile_aux,    &
        & profile_Type,   &
        & ircld_type,     &
        & raytracing_type  

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Logical,                Intent(in)    :: addaerosl
  Logical,                Intent(in)    :: addclouds
  Integer(Kind=jpim),     Intent(in)    :: nchannels
  Integer(Kind=jpim),     Intent(in)    :: nprofiles
  Integer(Kind=jpim),     Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),     Intent(in)    :: nlevels
  Integer(Kind=jpim),     Intent(in)    :: lprofiles(nchannels)
  Type(rttov_coef),       Intent(in)    :: coef
  Type(profile_aux),      Intent(in)    :: aux( nprofiles )
  Type(profile_aux),      Intent(in)    :: aux_tl( nprofiles )
  Type(profile_Type),     Intent(in)    :: profiles(nprofiles)
  Type(ircld_type),       Intent(in)    :: ircld
  Type(opdp_path_Type),   Intent(inout) :: opdp_path
  Type(opdp_path_Type),   Intent(inout) :: opdp_path_tl
  Type(transmission_Type),Intent(in)    :: transmission
  Type(transmission_Type),Intent(inout) :: transmission_tl
  Type(raytracing_type),  Intent(in)    :: raytracing
  Type(raytracing_type),  Intent(in)    :: raytracing_tl
  type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream
  type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream_tl
  Real(Kind=jprb),        Intent(in)    :: odsun_layer(nlevels,nchannels)
  Real(Kind=jprb),        Intent(in)    :: odsun_singlelayer(nlevels,nchannels)
  Real(Kind=jprb),        Intent(in)    :: od_frac(nchannels)
  Real(Kind=jprb),        Intent(in)    :: tausun_ref_surf(nchannels)         ! sat to surface transmittance 
  Real(Kind=jprb),        Intent(in)    :: tausun_ref(nlevels,nchannels)      ! sat to layer transmittance 
  Real(Kind=jprb),        Intent(in)    :: tausun_layer(nlevels,nchannels)
  Real(Kind=jprb),        Intent(in)    :: tausun_surf(nchannels)

!INTF

  !local variables:
  Real(Kind=jprb) :: od_singlelayer_tl(nlevels,nchannels)
  Real(Kind=jprb) :: od_surf_ac_tl(nchannels)
  Real(Kind=jprb) :: od_layer_tl(nlevels,nchannels)
  Real(Kind=jprb) :: opticaldepth_tl(nlevels,nchannels)
  Real(Kind=jprb) :: od_surf_tl(nchannels)
  Real(Kind=jprb) :: od_frac_tl(nchannels)

  Real(Kind=jprb) :: tausun_layer_tl(nlevels,nchannels)     ! sat to layer transmission at each frequency
  Real(Kind=jprb) :: tausun_surf_tl(nchannels)
!  Real(Kind=jprb) :: tau_layer(nlevels,nchannels)     ! sat to layer transmission at each frequency
!  Real(Kind=jprb) :: tau_surf(nchannels)              ! sat to surface transmission at each frequency 
!  Real(Kind=jprb) :: tau_surf_tl(nchannels)              ! sat to surface transmission at each frequency 
  Real(Kind=jprb) :: chanx

  Real(Kind=jprb),  Pointer :: debye_prof(:,:)
  Real(Kind=jprb),  Pointer :: debye_prof_tl(:,:)
  Integer(Kind=jpim) :: lev,chan,j,i
  Integer(Kind=jpim) :: prof

  Integer(Kind=jpim) :: ii,ist,levsurf
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_TL',0_jpim,ZHOOK_HANDLE)

  !----------------------------------------
  !2. Compute layer to space optical depths
  !----------------------------------------
  ! notes: apply gamma correction; check value is sensible and constrain
  ! if necessary.

  ! note that optical depth in the calculations is negative
  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then
        od_singlelayer_tl(1,j)   = -opdp_path_tl % sun_layer(1,j)
        do i=2,nlevels
          od_singlelayer_tl(i,j) = -(opdp_path_tl % sun_layer(i,j) -  opdp_path_tl % sun_layer(i-1,j))
        enddo
      endif 
    endif
  enddo

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
            Do i = 1, nlevels
              od_layer_tl(i,j) = opdp_path_tl % sun_layer(i,j)
            End Do
        Endif
      Endif
  Enddo

  Do j = 1, nchannels
     chan = channels(j)
     prof = lprofiles(j)
       if(profiles(prof)%addsolar)then
         if(coef%ss_val_chn(chan)==1)then
           od_layer_tl(:,j) = coef%ff_gam(chan) * od_layer_tl(:,j)
           od_singlelayer_tl(:,j) = coef%ff_gam(chan) * od_singlelayer_tl(:,j)
         End if
       End if
  enddo

  ! associated transmittances

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          do i=1,nlevels
             tausun_layer_tl(i,j) = od_layer_tl(i,j) * tausun_ref(i,j)
          enddo
        endif
      endif
  enddo

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          if(coef%tt_val_chn(chan)==1)then
            do lev=1,nlevels
              if(tausun_ref(lev,j)<coef%tt_a0(chan))then
                tausun_layer_tl(lev,j)=0._jprb
              endif
            enddo
          endif
        endif
      endif
  enddo

  !---------------------------------------------------------------------------------------
  !2. Compute optical depth and transmittance at surface
  !---------------------------------------------------------------------------------------

  Do j = 1, nchannels
     prof       = lprofiles(j)
     chan       = channels(j)
     levsurf    = aux(prof) % nearestlev_surf

     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then

         od_surf_tl(j) = od_layer_tl(aux(prof) % nearestlev_surf,j)                      + &
                & aux_tl(prof) % pfraction_surf                                          * &
                & (  odsun_layer(aux(prof) % nearestlev_surf-1,j)                        - &
                & odsun_layer(aux(prof) % nearestlev_surf  ,j)    )                      + &
                & aux(prof) % pfraction_surf                                             * &
                & (  od_layer_tl(aux(prof) % nearestlev_surf-1,j)                        - &
                & od_layer_tl(aux(prof) % nearestlev_surf  ,j) )  

         od_frac_tl(J)=aux_tl(prof) % pfraction_surf                                     * &
                & (odsun_layer(aux(prof) % nearestlev_surf-1,j)                          - &
                & odsun_layer(aux(prof) % nearestlev_surf  ,j))                          + &
                & od_layer_tl(aux(prof) % nearestlev_surf-1,j)                           * &
                & (aux(prof) % pfraction_surf-1)                                         + &
                & od_layer_tl(aux(prof) % nearestlev_surf  ,j)                           * &
                & (1-aux(prof) % pfraction_surf) 

          tausun_surf_tl(j) = od_surf_tl(j) * tausun_ref_surf(j) 

          if(coef%tt_val_chn(chan)==1)then
            if(tausun_ref_surf(j)<coef%tt_a0(chan))then
              tausun_surf_tl(j)=0._jprb
            endif
          endif

!---Loop over the streams-----------------------------------------------------------------

         if(addaerosl.or.addclouds)then
           do ist=0,ircld%nstream(prof)

             od_surf_ac_tl(j) =                                                          &
              & transmission_scatt_ir_stream_tl%opdpacsun(ist,j,levsurf)                 + &
              & aux(prof) % pfraction_surf                                               * &
              & (transmission_scatt_ir_stream_tl%opdpacsun(ist,j,levsurf-1)              - &
              & transmission_scatt_ir_stream_tl%opdpacsun(ist,j,levsurf))                + &
              & aux_tl(prof) % pfraction_surf                                            * &
              & (transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)                 - &
              & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf)) 

              transmission_tl%odsun_frac_ac(ist,J)=                                 &
              & aux_tl(prof) % pfraction_surf                                            * &
              & (transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)                 - &
              & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf))                   + &
              & transmission_scatt_ir_stream_tl%opdpacsun(ist,j,levsurf-1)               * &
              & (aux(prof) % pfraction_surf-1)                                           + &
              & transmission_scatt_ir_stream_tl%opdpacsun(ist,j,levsurf)                 * &
              & (1-aux(prof) % pfraction_surf) 

              transmission_tl%tau_surf_acsun(ist,j) =                               &
                  & -od_surf_ac_tl(j)                                                    * &
                  & transmission%tau_ref_surf_acsun(ist,j) 
              
              transmission_tl%odsun_frac_t(ist,J)   =                               &
                  & (-od_frac_tl(j)                                                 + &
                    & transmission_tl%odsun_frac_ac(ist,J))                         * &
                    & raytracing%pathsun(levsurf,prof)                                  / &
                    & (raytracing%pathsun(levsurf,prof)                                 + &
                    & raytracing%pathsat(levsurf,prof))                                 - &
                  & raytracing_tl%pathsat(levsurf,prof)                                 * &
                    & (-od_frac(j)                                                  + &
                    & transmission%odsun_frac_ac(ist,J))                            * &
                    & raytracing%pathsun(levsurf,prof)                                  / &
                    & (raytracing%pathsun(levsurf,prof)                                 + &
                    & raytracing%pathsat(levsurf,prof))**2                              + &
                  & raytracing_tl%pathsun(levsurf,prof)                                 * &
                    & (-od_frac(j)                                                  + &
                    & transmission%odsun_frac_ac(ist,J))                            / &
                    & (raytracing%pathsun(levsurf,prof)                                 + &
                    & raytracing%pathsat(levsurf,prof))                                 - &
                  & raytracing_tl%pathsun(levsurf,prof)                                 * &
                    & (-od_frac(j)                                                  + &
                    & transmission%odsun_frac_ac(ist,J))                            * &
                    & raytracing%pathsun(levsurf,prof)                                  / &
                    & (raytracing%pathsun(levsurf,prof)                                 + &
                    & raytracing%pathsat(levsurf,prof))**2 

              if(tausun_surf(j)>=0)then
                transmission_tl%tausun_surf_t(ist,j) =                              &
                  & tausun_surf_tl(j)                                               * &
                  & transmission%tau_surf_acsun(ist,J)                              + &
                  & transmission_tl%tau_surf_acsun(ist,J)                           * &
                  & tausun_surf(j) 
              else
                transmission_tl%tausun_surf_t(ist,j) =                              &
                  & tausun_surf_tl(j) 
              endif 

           enddo
         endif
!-----------------------------------------------------------------------------------------
       End if
     Endif
  End Do

  !---------------------------------------------------------------------------------------
  !3. Store transmittances for other streams
  !---------------------------------------------------------------------------------------

  Do j = 1, nchannels
    prof          = lprofiles(j)
    chan          = channels(j)
   
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then

        do ist=0,ircld%nstream(prof)
          transmission_tl % tausun_layer(:,ist,j)      = 0.0_JPRB
          transmission_tl % tausun_surf(ist,j)         = 0.0_JPRB
          transmission_tl % odsun_singlelayer(:,ist,j) = 0.0_JPRB
          transmission_tl % odsun_sfrac(ist,j)         = 0.0_JPRB
        enddo

          do ist=0,ircld%nstream(prof)
            if(addaerosl.or.addclouds)then
               
              do i=1,nlevels
                if(tausun_layer(i,j)>=0)then
                  transmission_tl % tausun_layer(i,ist,j) =    &
                    & tausun_layer_tl(i,j)                    * &
                    & exp(-transmission_scatt_ir_stream%opdpacsun(ist,j,i)) - &
                    & transmission_scatt_ir_stream_tl%opdpacsun(ist,j,i)    * &
                    & tausun_layer(i,j)                    * &
                    & exp(-transmission_scatt_ir_stream%opdpacsun(ist,j,i)) 
                else
                    transmission_tl % tausun_layer(i,ist,j) =                 &
                             & tausun_layer_tl(i,j) 
                endif
              enddo

              transmission_tl % tausun_surf(ist,j) =                          &
                        & transmission_tl %tausun_surf_t(ist,j)
              transmission_tl % odsun_sfrac(ist,j)       =                    &
                      & transmission_tl%odsun_frac_t(ist,J) 

                   do i=1,nlevels
                     transmission_tl % odsun_singlelayer(i,ist,j)=                       &
                        & (od_singlelayer_tl(i,j)                  + &
                        & transmission_scatt_ir_stream_tl%opdpaclsun(ist,j,i))        * &
                          & raytracing%pathsun(i,prof)                                  / &
                          & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))    - &
                        & raytracing_tl%pathsat(i,prof)                                 * &
                          & (odsun_singlelayer(i,j)                   + &
                          & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))         * &
                          & raytracing%pathsun(i,prof)                                  / &
                          & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))**2 + &
                        & raytracing_tl%pathsun(i,prof)                                 * &
                          & (odsun_singlelayer(i,j)                        + &
                          & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))         / &
                          & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))    - &
                        & raytracing_tl%pathsun(i,prof)                                 * &
                          & (odsun_singlelayer(i,j)       + &       
                          & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))         * &
                          & raytracing%pathsun(i,prof)                                  / &
                          & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))**2 

                     transmission_scatt_ir_stream_tl%opdpext(ist,j,i)=                &
                      & od_singlelayer_tl(i,j)                     + &
                      & transmission_scatt_ir_stream_tl%opdpabs(ist,j,i)              + &
                      & transmission_scatt_ir_stream_tl%opdpsca(ist,j,i) 

                     if(transmission_scatt_ir_stream%opdpext(ist,j,i)/=0._jprb)then     
                       transmission_scatt_ir_stream_tl%ssa(ist,j,i)                 = &
                         & transmission_scatt_ir_stream_tl%opdpsca(ist,j,i)           / &
                         & transmission_scatt_ir_stream%opdpext(ist,j,i)              - &
                         & transmission_scatt_ir_stream_tl%opdpext(ist,j,i)           * &
                         & transmission_scatt_ir_stream%opdpsca(ist,j,i)              / &
                         & transmission_scatt_ir_stream%opdpext(ist,j,i)**2 
                     endif
                   enddo
            else
              transmission_tl % tausun_layer(:,ist,j) =                                  &
                           & tausun_layer_tl(:,j) 
              transmission_tl % tausun_surf(ist,j)    =                                  &
                           & tausun_surf_tl(j) 

            endif
          Enddo

        End If 
      End If
  End Do 
IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_TL',1_jpim,ZHOOK_HANDLE)
End Subroutine rttov_transmit_9_solar_tl
