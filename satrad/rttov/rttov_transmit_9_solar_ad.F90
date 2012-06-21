Subroutine rttov_transmit_9_solar_ad( &
      & addaerosl,       &! in
      & addclouds,       &! in
      & nchannels,       &! in
      & nprofiles,       &! in
      & nlevels,         &! in
      & channels,        &! in
      & lprofiles,       &! in
      & profiles,        &!in
      & aux,             &! in
      & aux_ad,          &! inout
      & coef,            &! in
      & raytracing  ,    &! in
      & raytracing_ad  , &! in
      & ircld,           &
      & opdp_path,         &! in
      & opdp_path_ad,      &! in
      & odsun_layer,       & ! out
      & odsun_singlelayer, & ! out
      & od_frac,           &! out
      & transmission,    &! in
      & transmission_ad ,&
      & transmission_scatt_ir_stream,&
      & transmission_scatt_ir_stream_ad,& ! inout  
      & tausun_ref,                  &! in
      & tausun_ref_surf,             &! in
      & tausun_layer,                &! in
      & tausun_surf)                  ! in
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
        & opdp_path_Type     ,&
        & transmission_Type  ,&
        & transmission_scatt_ir_type       ,   &
        & profile_aux,    &
        & profile_type,   &
        & ircld_type,     &
        & raytracing_type  

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Logical,             Intent(in)    :: addaerosl
  Logical,             Intent(in)    :: addclouds
  Integer(Kind=jpim),   Intent(in)    :: nchannels
  Integer(Kind=jpim),   Intent(in)    :: nprofiles
  Integer(Kind=jpim),   Intent(in)    :: nlevels
  Integer(Kind=jpim),   Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),   Intent(in)    :: lprofiles(nchannels)
  Type(rttov_coef)     , Intent(in)    :: coef
  Type(profile_aux)   ,  Intent(in)    :: aux( nprofiles )
  Type(profile_aux)   ,  Intent(inout) :: aux_ad( nprofiles )
  Type(profile_Type),    Intent(in)    :: profiles(nprofiles)
  Type(ircld_type)   ,  Intent(in)    :: ircld
  Type(opdp_path_Type),   Intent(inout) :: opdp_path
  Type(opdp_path_Type),   Intent(inout) :: opdp_path_ad
  Type(transmission_Type),Intent(in)   :: transmission    
  Type(transmission_Type),Intent(inout):: transmission_ad  
  Type(raytracing_type),intent(in)      :: raytracing
  Type(raytracing_type),intent(inout)      :: raytracing_ad
  type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream
  type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream_ad
  Real(Kind=jprb), Intent(in) :: odsun_layer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: odsun_singlelayer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: od_frac(nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_ref(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_ref_surf(nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_layer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_surf(nchannels)

!INTF

  !local variables:
  Real(Kind=jprb) :: od_singlelayer_ad(nlevels,nchannels)
  Real(Kind=jprb) :: od_surf_ac_ad(nchannels)
  Real(Kind=jprb) :: od_layer_ad(nlevels,nchannels)
  Real(Kind=jprb) :: od_surf_ad(nchannels)
  Real(Kind=jprb) :: od_frac_ad(nchannels)

  Real(Kind=jprb) :: tausun_layer_ad(nlevels,nchannels) ! sat to layer transmission at each frequency
  Real(Kind=jprb) :: tausun_surf_ad(nchannels)
!  Real(Kind=jprb) :: tau_layer(nlevels,nchannels) ! sat to layer transmission at each frequency
  Real(Kind=jprb) :: chanx

  Real(Kind=jprb),  Pointer :: debye_prof(:,:)
  Real(Kind=jprb),  Pointer :: debye_prof_ad(:,:)
  Integer(Kind=jpim) :: lev,chan,i,j,ist,levsurf
  Integer(Kind=jpim) :: prof

  Integer(Kind=jpim) :: II
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_AD',0_jpim,ZHOOK_HANDLE)

  !---------------------------------------------------------------------------------------
  !AD of store transmittances for other polarisations
  !---------------------------------------------------------------------------------------

  od_layer_ad(:,:)     = 0._JPRB
 
  tausun_layer_ad   (:, :) = 0.0_JPRB
  od_singlelayer_ad (:,:)  = 0.0_JPRB
  tausun_surf_ad    (:)    = 0.0_JPRB
  od_frac_ad        (:)    = 0.0_JPRB

  od_surf_ad             (:)    = 0.0_JPRB
  od_surf_ac_ad          (:)    = 0.0_JPRB
  
  Do j =nchannels,1,-1
     prof       = lprofiles(j)       ! Profile index
     chan       = channels(j)

     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then
           do ist=ircld%nstream(prof),0,-1
             if(addaerosl.or.addclouds)then
               do i=nlevels,1,-1
                 if(transmission_scatt_ir_stream%opdpext(ist,j,i)/=0._jprb)then

                   transmission_scatt_ir_stream_ad%opdpsca(ist,j,i)=                  &
                                 & transmission_scatt_ir_stream_ad%opdpsca(ist,j,i)   + &
                                 & transmission_scatt_ir_stream_ad%ssa(ist,j,i)       / &
                                 & transmission_scatt_ir_stream%opdpext(ist,j,i) 

                   transmission_scatt_ir_stream_ad%opdpext(ist,j,i)                 = &
                                 & transmission_scatt_ir_stream_ad%opdpext(ist,j,i)   - &
                                 & transmission_scatt_ir_stream_ad%ssa(ist,j,i)       * &
                                 & transmission_scatt_ir_stream%opdpsca(ist,j,i)      / &
                                 & transmission_scatt_ir_stream%opdpext(ist,j,i)**2 
                 endif

                 od_singlelayer_ad(i,j)=od_singlelayer_ad(i,j)         + &
                                 & transmission_scatt_ir_stream_ad%opdpext(ist,j,i) 

                 transmission_scatt_ir_stream_ad%opdpabs(ist,j,i)=                    &
                                 & transmission_scatt_ir_stream_ad%opdpabs(ist,j,i)   + &
                                 & transmission_scatt_ir_stream_ad%opdpext(ist,j,i) 

                 transmission_scatt_ir_stream_ad%opdpsca(ist,j,i)=                    &
                                 & transmission_scatt_ir_stream_ad%opdpsca(ist,j,i)   + &
                                 & transmission_scatt_ir_stream_ad%opdpext(ist,j,i) 

               od_singlelayer_ad(i,j)=od_singlelayer_ad(i,j)           + &
                                 & transmission_ad % odsun_singlelayer(i,ist,j)          * &
                                 & raytracing%pathsun(i,prof)                           / &
                                 & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof)) 

               transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,i)=                   &
                              & transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,i)   + &
                              & transmission_ad % odsun_singlelayer(i,ist,j)             * &
                              & raytracing%pathsun(i,prof)                              / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof)) 

               raytracing_ad%pathsat(i,prof)=raytracing_ad%pathsat(i,prof)           - &
                              & transmission_ad % odsun_singlelayer(i,ist,j)             * &
                              & (odsun_singlelayer(i,j)              + &
                              & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))     * &
                              & raytracing%pathsun(i,prof)                              / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))**2 

               raytracing_ad%pathsun(i,prof)=raytracing_ad%pathsun(i,prof)           + &
                              & transmission_ad % odsun_singlelayer(i,ist,j)             * &
                              & (odsun_singlelayer(i,j)               + &
                              & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))     / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof)) 

               raytracing_ad%pathsun(i,prof)=raytracing_ad%pathsun(i,prof)           - &
                              & transmission_ad % odsun_singlelayer(i,ist,j)             * &
                              & (odsun_singlelayer(i,j)               + &
                              & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))     * &
                              & raytracing%pathsun(i,prof)                              / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))**2 

               enddo

               transmission_ad%odsun_frac_t(ist,J) =                                &
                                 & transmission_ad%odsun_frac_t(ist,J)              + &
                                 & transmission_ad%odsun_sfrac(ist,j) 

               transmission_ad %tausun_surf_t(ist,j) =                           &
                                 & transmission_ad %tausun_surf_t(ist,j)         + &
                                 & transmission_ad % tausun_surf(ist,j) 

               do i=nlevels,1,-1
                 if(tausun_layer(i,j)>=0)then
                   tausun_layer_ad(i,j)=tausun_layer_ad(i,j)           + &
                             & transmission_ad % tausun_layer(i,ist,j)                   * &
                             & exp(-transmission_scatt_ir_stream%opdpacsun(ist,j,i)) 

                   transmission_scatt_ir_stream_ad%opdpacsun(ist,j,i)=                &
                             & transmission_scatt_ir_stream_ad%opdpacsun(ist,j,i)     - &
                             & transmission_ad % tausun_layer(i,ist,j)           * &
                             & tausun_layer(i,j)                * &
                             & exp(-transmission_scatt_ir_stream%opdpacsun(ist,j,i)) 
                 else
                   tausun_layer_ad(i,j)=tausun_layer_ad(i,j)           + &
                             & transmission_ad % tausun_layer(i,ist,j) 
                 endif
               enddo

             else
               tausun_layer_ad(:,j) = tausun_layer_ad(:,j)             + &
                             & transmission_ad % tausun_layer(:,ist,j) 
               tausun_surf_ad(j)    = tausun_surf_ad(j)                + &
                             & transmission_ad % tausun_surf(ist,j) 
             Endif
           End do 
         End If

         do ist=0,ircld%nstream(prof)
           transmission_ad % tausun_layer(:,ist,j)      = 0.0_JPRB
           transmission_ad % tausun_surf(ist,j)         = 0.0_JPRB
           transmission_ad % odsun_singlelayer(:,ist,j) = 0.0_JPRB
           transmission_ad % odsun_sfrac(ist,j)         = 0.0_JPRB
         enddo

       End If
  End Do  
  
  !---------------------------------------------------------------------------------------
  !AD of compute optical depth and transmittance at surface
  !---------------------------------------------------------------------------------------

  Do j = 1, nchannels
     prof       = lprofiles(j)
     chan       = channels(j) 
     levsurf    = aux(prof) % nearestlev_surf

     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then

!---Loop over the streams-----------------------------------------------------------------

         if(addaerosl.or.addclouds)then
           do ist=ircld%nstream(prof),0,-1

             if(tausun_surf(j)>=0)then
               tausun_surf_ad(j)=tausun_surf_ad(j)                           + &
                   & transmission_ad%tausun_surf_t(ist,j)                           * &
                   & transmission%tau_surf_acsun(ist,J) 

               transmission_ad%tau_surf_acsun(ist,J)=                               &
                   & transmission_ad%tau_surf_acsun(ist,J)                          + &
                   & transmission_ad%tausun_surf_t(ist,j)*tausun_surf(j) 
             else
               tausun_surf_ad(j)=tausun_surf_ad(j)                           + &
                   & transmission_ad%tausun_surf_t(ist,j) 
             endif

             od_frac_ad(j)=od_frac_ad(j)-                                      &
                   & transmission_ad%odsun_frac_t(ist,J)                            * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof)) 

             transmission_ad%odsun_frac_ac(ist,J)=                                  &
                   & transmission_ad%odsun_frac_ac(ist,J)                           + &
                   & transmission_ad%odsun_frac_t(ist,J)                            * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof)) 

             raytracing_ad%pathsat(levsurf,prof)=raytracing_ad%pathsat(levsurf,prof) - &
                   & transmission_ad%odsun_frac_t(ist,J)                            * &
                   & (-od_frac(j)                                                   + &
                   & transmission%odsun_frac_ac(ist,J))                             * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof))**2 
  
             raytracing_ad%pathsun(levsurf,prof)=raytracing_ad%pathsun(levsurf,prof) + &
                   & transmission_ad%odsun_frac_t(ist,J)                            * &
                   & (-od_frac(j)                                                   + &
                   & transmission%odsun_frac_ac(ist,J))                             / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof)) 

             raytracing_ad%pathsun(levsurf,prof)=raytracing_ad%pathsun(levsurf,prof) - &
                   & transmission_ad%odsun_frac_t(ist,J)                            * &
                   & (-od_frac(j)                                                   + &
                   & transmission%odsun_frac_ac(ist,J))                             * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof))**2 

             od_surf_ac_ad(j)=od_surf_ac_ad(j)                                         - &
                   & transmission_ad%tau_surf_acsun(ist,j)                          * &
                   & transmission%tau_ref_surf_acsun(ist,j) 

             aux_ad(prof) % pfraction_surf=aux_ad(prof)%pfraction_surf                 + &
                   & transmission_ad%odsun_frac_ac(ist,J)                           * &
                   & (transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)            - &
                   & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf)) 

             transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf-1)=                 &
                   & transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf-1)          + &
                   & transmission_ad%odsun_frac_ac(ist,J)                           * &
                   & (aux(prof) % pfraction_surf-1._jprb) 

             transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf)=                   &
                   & transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf)            + &
                   & transmission_ad%odsun_frac_ac(ist,J)                           * &
                   & (1._jprb-aux(prof) % pfraction_surf) 

             transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf) =                  &
                   & transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf)            + &
                   & od_surf_ac_ad(j)* (1._JPRB - aux(prof) % pfraction_surf ) 

             transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf-1) =                &
                   & transmission_scatt_ir_stream_ad%opdpacsun(ist,j,levsurf-1)          + &
                   & od_surf_ac_ad(j) * aux(prof) % pfraction_surf 

             aux_ad(prof) % pfraction_surf = aux_ad(prof) % pfraction_surf             + &
                   & od_surf_ac_ad(j)                                                    * &
                   & (transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)            - &
                   & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf)) 

             od_surf_ac_ad(j) = 0._JPRB

           enddo
         endif

          if(coef%tt_val_chn(chan)==1)then
            if(tausun_surf(j)<coef%tt_a0(chan))then
              tausun_surf_ad(j)=0._jprb
            endif
          endif

          od_surf_ad(j)=od_surf_ad(j)+tausun_surf_ad(j)* tausun_ref_surf(j)

          aux_ad(prof) % pfraction_surf=aux_ad(prof)%pfraction_surf+od_frac_ad(J)        * &
                 & (odsun_layer(aux(prof) % nearestlev_surf-1,j)                         - &
                 & odsun_layer(aux(prof) % nearestlev_surf  ,j)) 

          od_layer_ad(aux(prof) % nearestlev_surf-1,j)=                                    &
                 & od_layer_ad(aux(prof) % nearestlev_surf-1,j)                          + &
                 & od_frac_ad(J)*(aux(prof) % pfraction_surf-1._jprb)  !!!!!!!!!!!! 

          od_layer_ad(aux(prof) % nearestlev_surf  ,j)=                                    &
                 & od_layer_ad(aux(prof) % nearestlev_surf  ,j)                          + &
                 & od_frac_ad(J)*(1._jprb-aux(prof) % pfraction_surf)     

          od_layer_ad(aux(prof) % nearestlev_surf,j) =                                     &
                 & od_layer_ad(aux(prof) % nearestlev_surf,j)                            + &
                 & od_surf_ad(j) * (1._JPRB - aux(prof) % pfraction_surf )  

          od_layer_ad(aux(prof) % nearestlev_surf-1,j)                                   = &
                 & od_layer_ad(aux(prof) % nearestlev_surf-1,j)                          + &
                 & od_surf_ad(j) * aux(prof) % pfraction_surf  

          aux_ad(prof) % pfraction_surf =aux_ad(prof) % pfraction_surf + od_surf_ad(j) * &
                 & (odsun_layer(aux(prof) % nearestlev_surf-1,j)                       - &
                 & odsun_layer(aux(prof) % nearestlev_surf  ,j) )  

          od_surf_ad(j) = 0._JPRB

       Endif
     Endif
  End Do

  !-------------------------------------------
  !AD of assemble layer optical depths
  !-------------------------------------------

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then 
        if(coef%ss_val_chn(chan)==1)then
          if(coef%tt_val_chn(chan)==1)then
            do lev=1,nlevels
              if(tausun_ref(lev,j)<coef%tt_a0(chan))then
                tausun_layer_ad(lev,j)=0._jprb
              endif
            enddo
          endif
        endif
      endif
  enddo

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          do i=1,nlevels
             od_layer_ad(i,j) = od_layer_ad(i,j) + tausun_layer_ad(i,j) * &
                                & tausun_ref(i,j) 
          enddo
        endif
      endif
  enddo

  !transmission_ad % tau_layer(:,:) = 0.

  Do j = 1, nchannels
     chan = channels(j)
     prof = lprofiles(j)
     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then
         od_singlelayer_ad(:,j) = coef%ff_gam(chan) * od_singlelayer_ad(:,j) 
         od_layer_ad(:,j)       = coef%ff_gam(chan) * od_layer_ad(:,j)
       End If
     End If
  End Do

  ! ad of level to space optical depths
  opdp_path_ad % sun_layer(:,:) = opdp_path_ad % sun_layer(:,:) + od_layer_ad(:,:)

  ! ad of single layer optical depths
  Do lev = nlevels,2,-1
     opdp_path_ad % sun_layer(lev-1,:) = opdp_path_ad % sun_layer(lev-1,:) + od_singlelayer_ad(lev,:)
     opdp_path_ad % sun_layer(lev,:)   = opdp_path_ad % sun_layer(lev,:)   - od_singlelayer_ad(lev,:)
  End Do
  opdp_path_ad % sun_layer(1,:) = opdp_path_ad % sun_layer(1,:) - od_singlelayer_ad(1,:)


IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_AD',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_transmit_9_solar_ad
