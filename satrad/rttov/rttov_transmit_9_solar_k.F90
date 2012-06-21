subroutine rttov_transmit_9_solar_k(   &
      & addaerosl,                       &! in
      & addclouds,                       &! in
      & nchannels,                       &! in
      & nprofiles,                       &! in
      & nlevels,                         &! in
      & channels,                        &! in
      & lprofiles,                       &! in
      & profiles,                        &! in
      & aux,                             &! in
      & aux_k,                           &! inout
      & coef,                            &! in
      & raytracing  ,                    &! in
      & raytracing_k  ,                  &! in
      & ircld,                           &!
      & opdp_path,                       &! in
      & opdp_path_k,                    &! in
      & odsun_layer,                     &! out
      & odsun_singlelayer,               &! out
      & od_frac,                         &! out
      & transmission,                    &! in
      & transmission_k,                  &
      & transmission_scatt_ir_stream,    &
      & transmission_scatt_ir_stream_k,  &! inout  
      & tausun_ref,                      &! in
      & tausun_ref_surf,                 &! in
      & tausun_layer,                    &! in
      & tausun_surf)                      ! in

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

  Use rttov_types, Only :             &
        & rttov_coef     ,             &
        & opdp_path_Type     ,         &
        & transmission_Type,           &
        & transmission_scatt_ir_type,  &
        & profile_aux,                 &
        & profile_type,                &
        & ircld_type,                  &
        & raytracing_type  

  Use parkind1, Only : jpim,jprb
  Implicit None

  !subroutine arguments:
  Logical,                           Intent(in)    :: addaerosl
  Logical,                           Intent(in)    :: addclouds
  Integer(Kind=jpim),                Intent(in)    :: nchannels
  Integer(Kind=jpim),                Intent(in)    :: nprofiles
  Integer(Kind=jpim),                Intent(in)    :: nlevels
  Integer(Kind=jpim),                Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),                Intent(in)    :: lprofiles(nchannels)
  Type(rttov_coef),                  Intent(in)    :: coef
  Type(profile_aux),                 Intent(in)    :: aux( nprofiles )
  Type(profile_aux),                 Intent(inout) :: aux_k( nchannels )
  Type(profile_Type),                Intent(in)    :: profiles(nprofiles)
  Type(ircld_type),                  Intent(in)    :: ircld
  Type(opdp_path_Type),              Intent(inout) :: opdp_path
  Type(opdp_path_Type),              Intent(inout) :: opdp_path_k
  Type(transmission_Type),           Intent(in)    :: transmission
  Type(transmission_Type),           Intent(inout) :: transmission_k
  Type(raytracing_type),             intent(in)    :: raytracing
  Type(raytracing_type),             intent(inout) :: raytracing_k
  type(transmission_scatt_ir_type) , intent(inout) :: transmission_scatt_ir_stream
  type(transmission_scatt_ir_type) , intent(inout) :: transmission_scatt_ir_stream_k
  Real(Kind=jprb), Intent(in) :: odsun_layer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: odsun_singlelayer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: od_frac(nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_ref(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_ref_surf(nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_layer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_surf(nchannels)

!INTF

  !local variables:
  Real(Kind=jprb) :: od_singlelayer_k(nlevels,nchannels)
  Real(Kind=jprb) :: od_surf_ac_k(nchannels)
  Real(Kind=jprb) :: od_layer_k(nlevels,nchannels)
  Real(Kind=jprb) :: od_surf_k(nchannels)
  Real(Kind=jprb) :: od_frac_k(nchannels)

  Real(Kind=jprb) :: tausun_layer_k(nlevels,nchannels) ! sat to layer transmission at each frequency
  Real(Kind=jprb) :: tausun_surf_k(nchannels)
!  Real(Kind=jprb) :: tau_layer(nlevels,nchannels)      ! sat to layer transmission at each frequency
  Real(Kind=jprb) :: chanx 

  Real(Kind=jprb),  Pointer :: debye_prof(:,:)
  Real(Kind=jprb),  Pointer :: debye_prof_k(:,:)
  Integer(Kind=jpim) :: lev,chan,i,j,ii,ist
  Integer(Kind=jpim) :: prof,levsurf

REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !---------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_K',0_jpim,ZHOOK_HANDLE)

  !---------------------------------------------------------------------------------------
  !K of store transmittances for other polarisations
  !---------------------------------------------------------------------------------------

  od_layer_k(:,:)     = 0._JPRB

  tausun_layer_k   (:, :) = 0.0_JPRB
  od_singlelayer_k (:,:)  = 0.0_JPRB
  tausun_surf_k    (:)    = 0.0_JPRB
  od_frac_k        (:)    = 0.0_JPRB

  od_surf_k             (:)    = 0.0_JPRB
  od_surf_ac_k          (:)    = 0.0_JPRB

  Do j =nchannels,1,-1
     prof       = lprofiles(j)                  ! Profile index
     chan       = channels(j)

     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then

           do ist=ircld%nstream(prof),0,-1
             if(addaerosl.or.addclouds)then
               do i=nlevels,1,-1
                 if(transmission_scatt_ir_stream%opdpext(ist,j,i)/=0._jprb)then

                   transmission_scatt_ir_stream_k%opdpsca(ist,j,i)=                      &
                                 & transmission_scatt_ir_stream_k%opdpsca(ist,j,i)       + &
                                 & transmission_scatt_ir_stream_k%ssa(ist,j,i)           / &
                                 & transmission_scatt_ir_stream%opdpext(ist,j,i) 

                   transmission_scatt_ir_stream_k%opdpext(ist,j,i)              =        &
                                 & transmission_scatt_ir_stream_k%opdpext(ist,j,i)       - &
                                 & transmission_scatt_ir_stream_k%ssa(ist,j,i)           * &
                                 & transmission_scatt_ir_stream%opdpsca(ist,j,i)         / &
                                 & transmission_scatt_ir_stream%opdpext(ist,j,i)**2 
                 endif

                 od_singlelayer_k(i,j)=od_singlelayer_k(i,j)           + &
                                 & transmission_scatt_ir_stream_k%opdpext(ist,j,i) 

                 transmission_scatt_ir_stream_k%opdpabs(ist,j,i)=                        &
                                 & transmission_scatt_ir_stream_k%opdpabs(ist,j,i)       + &
                                 & transmission_scatt_ir_stream_k%opdpext(ist,j,i) 

                 transmission_scatt_ir_stream_k%opdpsca(ist,j,i)=                        &
                                 & transmission_scatt_ir_stream_k%opdpsca(ist,j,i)       + &
                                 & transmission_scatt_ir_stream_k%opdpext(ist,j,i) 

               od_singlelayer_k(i,j)=od_singlelayer_k(i,j)             + &
                                 & transmission_k % odsun_singlelayer(i,ist,j)           * &
                                 & raytracing%pathsun(i,prof)                           / &
                                 & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof)) 

               transmission_scatt_ir_stream_k%opdpaclsun(ist,j,i)=                       &
                              & transmission_scatt_ir_stream_k%opdpaclsun(ist,j,i)       + &
                              & transmission_k % odsun_singlelayer(i,ist,j)              * &
                              & raytracing%pathsun(i,prof)                              / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof)) 

               raytracing_k%pathsat(i,j)=raytracing_k%pathsat(i,j)                   - &
                              & transmission_k % odsun_singlelayer(i,ist,j)              * &
                              & (odsun_singlelayer(i,j)              + &
                              & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))        * &
                              & raytracing%pathsun(i,prof)                              / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))**2 

               raytracing_k%pathsun(i,j)=raytracing_k%pathsun(i,j)                   + &
                              & transmission_k % odsun_singlelayer(i,ist,j)              * &
                              & (odsun_singlelayer(i,j)               + &
                              & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))        / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof)) 

               raytracing_k%pathsun(i,j)=raytracing_k%pathsun(i,j)                   - &
                              & transmission_k % odsun_singlelayer(i,ist,j)              * &
                              & (odsun_singlelayer(i,j)               + &
                              & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))        * &
                              & raytracing%pathsun(i,prof)                              / &
                              & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof))**2 
               enddo

               transmission_k%odsun_frac_t(ist,J) =                                 &
                                 & transmission_k%odsun_frac_t(ist,J)               + &
                                 & transmission_k%odsun_sfrac(ist,j) 

               transmission_k %tausun_surf_t(ist,j) =                            &
                                 & transmission_k %tausun_surf_t(ist,j)          + &
                                 & transmission_k % tausun_surf(ist,j) 

               do i=nlevels,1,-1
                 if(tausun_layer(i,j)>=0)then
                   tausun_layer_k(i,j)=tausun_layer_k(i,j)             + &
                             & transmission_k % tausun_layer(i,ist,j)                    * &
                             & exp(-transmission_scatt_ir_stream%opdpacsun(ist,j,i)) 

                   transmission_scatt_ir_stream_k%opdpacsun(ist,j,i)=                    &
                             & transmission_scatt_ir_stream_k%opdpacsun(ist,j,i)         - &
                             & transmission_k % tausun_layer(i,ist,j)                    * &
                             & tausun_layer(i,j)                                 * &
                             & exp(-transmission_scatt_ir_stream%opdpacsun(ist,j,i)) 
                 else
                   tausun_layer_k(i,j)=tausun_layer_k(i,j)             + &
                             & transmission_k % tausun_layer(i,ist,j) 
                 endif
               enddo

             else
               tausun_layer_k(:,j) = tausun_layer_k(:,j)               + &
                             & transmission_k % tausun_layer(:,ist,j) 
               tausun_surf_k(j)    = tausun_surf_k(j)                  + &
                             & transmission_k % tausun_surf(ist,j) 
             Endif
           End do

         do ist=0,ircld%nstream(prof)
           transmission_k % tausun_layer(:,ist,j)      = 0.0_JPRB
           transmission_k % tausun_surf(ist,j)         = 0.0_JPRB
           transmission_k % odsun_singlelayer(:,ist,j) = 0.0_JPRB
           transmission_k % odsun_sfrac(ist,j)         = 0.0_JPRB
         enddo
       End If
    End If
  End Do

  !---------------------------------------------------------------------------------------
  !K of compute optical depth and transmittance at surface
  !---------------------------------------------------------------------------------------

  Do j = 1, nchannels
     prof  = lprofiles(j)      ! Profile index
     chan  = channels(j)
     levsurf    = aux(prof) % nearestlev_surf

     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then

!---Loop over the streams-----------------------------------------------------------------

         if(addaerosl.or.addclouds)then
           do ist=ircld%nstream(prof),0,-1

             if(tausun_surf(j)>=0)then
               tausun_surf_k(j)=tausun_surf_k(j)                             + &
                   & transmission_k%tausun_surf_t(ist,j)                            * &
                   & transmission%tau_surf_acsun(ist,J) 

               transmission_k%tau_surf_acsun(ist,J)=                                &
                   & transmission_k%tau_surf_acsun(ist,J)                           + &
                   & transmission_k%tausun_surf_t(ist,j)*tausun_surf(j) 
             else
               tausun_surf_k(j)=tausun_surf_k(j)                             + &
                   & transmission_k%tausun_surf_t(ist,j) 
             endif

             od_frac_k(j)=od_frac_k(j)-                                        &
                   & transmission_k%odsun_frac_t(ist,J)                             * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof)) 

             transmission_k%odsun_frac_ac(ist,J)=                                   &
                   & transmission_k%odsun_frac_ac(ist,J)                            + &
                   & transmission_k%odsun_frac_t(ist,J)                             * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof)) 

             raytracing_k%pathsat(levsurf,j)=raytracing_k%pathsat(levsurf,j)         - &
                   & transmission_k%odsun_frac_t(ist,J)                             * &
                   & (-od_frac(j)                                                   + &
                   & transmission%odsun_frac_ac(ist,J))                             * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof))**2 

             raytracing_k%pathsun(levsurf,j)=raytracing_k%pathsun(levsurf,j)         + &
                   & transmission_k%odsun_frac_t(ist,J)                             * &
                   & (-od_frac(j)                                                   + &
                   & transmission%odsun_frac_ac(ist,J))                             / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof)) 

             raytracing_k%pathsun(levsurf,j)=raytracing_k%pathsun(levsurf,j)         - &
                   & transmission_k%odsun_frac_t(ist,J)                             * &
                   & (-od_frac(j)                                                   + &
                   & transmission%odsun_frac_ac(ist,J))                             * &
                   & raytracing%pathsun(levsurf,prof)                                   / &
                   & (raytracing%pathsun(levsurf,prof)                                  + &
                   & raytracing%pathsat(levsurf,prof))**2 

             od_surf_ac_k(j)=od_surf_ac_k(j)                                           - &
                   & transmission_k%tau_surf_acsun(ist,j)                           * &
                   & transmission%tau_ref_surf_acsun(ist,j) 

             aux_k(j) % pfraction_surf=aux_k(j)%pfraction_surf                         + &
                   & transmission_k%odsun_frac_ac(ist,J)                            * &
                   & (transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)            - &
                   & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf)) 

             transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf-1)=                  &
                   & transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf-1)           + &
                   & transmission_k%odsun_frac_ac(ist,J)                            * &
                   & (aux(prof) % pfraction_surf-1._jprb) 

             transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf)=                    &
                   & transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf)             + &
                   & transmission_k%odsun_frac_ac(ist,J)                            * &
                   & (1._jprb-aux(prof) % pfraction_surf) 

             transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf) =                   &
                   & transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf)             + &
                   & od_surf_ac_k(j)* (1._JPRB - aux(prof) % pfraction_surf ) 

             transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf-1) =                 &
                   & transmission_scatt_ir_stream_k%opdpacsun(ist,j,levsurf-1)           + &
                   & od_surf_ac_k(j) * aux(prof) % pfraction_surf 

             aux_k(j) % pfraction_surf = aux_k(j) % pfraction_surf                     + &
                   & od_surf_ac_k(j)                                                     * &
                   & (transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)            - &
                   & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf)) 

             od_surf_ac_k(j) = 0._JPRB

           enddo
         endif

          if(coef%tt_val_chn(chan)==1)then
            if(tausun_surf(j)<coef%tt_a0(chan))then
              tausun_surf_k(j)=0._jprb
            endif
          endif


          od_surf_k(j)=od_surf_k(j)+tausun_surf_k(j)* tausun_ref_surf(j)

          aux_k(j) % pfraction_surf=aux_k(j)%pfraction_surf+od_frac_k(J)              * &
                 & (odsun_layer(aux(prof) % nearestlev_surf-1,j)                      - &
                 & odsun_layer(aux(prof) % nearestlev_surf  ,j)) 

          od_layer_k(aux(prof) % nearestlev_surf-1,j)=                                  &
                 & od_layer_k(aux(prof) % nearestlev_surf-1,j)                        + &
                 & od_frac_k(J)*(aux(prof) % pfraction_surf-1._jprb)  !!!!!!!!!!!! 

          od_layer_k(aux(prof) % nearestlev_surf  ,j)=                                  &
                 & od_layer_k(aux(prof) % nearestlev_surf  ,j)                        + &
                 & od_frac_k(J)*(1._jprb-aux(prof) % pfraction_surf) 

          od_layer_k(aux(prof) % nearestlev_surf,j) =                                   &
                 & od_layer_k(aux(prof) % nearestlev_surf,j)                          + &
                 & od_surf_k(j) * (1._JPRB - aux(prof) % pfraction_surf ) 

          od_layer_k(aux(prof) % nearestlev_surf-1,j)                                 = &
                 & od_layer_k(aux(prof) % nearestlev_surf-1,j)                        + &
                 & od_surf_k(j) * aux(prof) % pfraction_surf 

          aux_k(j) % pfraction_surf =aux_k(j) % pfraction_surf + od_surf_k(j)         * &
                 & (odsun_layer(aux(prof) % nearestlev_surf-1,j)                      - &
                 & odsun_layer(aux(prof) % nearestlev_surf  ,j) ) 

          od_surf_k(j) = 0._JPRB

       Endif
     Endif
  End Do

  !-------------------------------------------
  !K of assemble layer optical depths
  !-------------------------------------------

  Do j = 1, nchannels
     prof  = lprofiles(j)      ! Profile index
     chan  = channels(j)
       if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            if(coef%tt_val_chn(chan)==1)then
              do lev=1,nlevels
                if(tausun_ref(lev,j)<coef%tt_a0(chan))then
                  tausun_layer_k(lev,j)=0._jprb 
                endif
              enddo
            endif
          Endif
        Endif
  End Do

  do j=1, nchannels 
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          do i=1,nlevels
            od_layer_k(i,j) = od_layer_k(i,j) + tausun_layer_k(i,j) * &
	                      & tausun_ref(i,j) 
          enddo
        endif
      endif
  enddo

  Do j = 1, nchannels
     chan = channels(j)
     prof = lprofiles(j)
     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then
         od_singlelayer_k(:,j) = coef%ff_gam(chan) * od_singlelayer_k(:,j) 
         od_layer_k(:,j)       = coef%ff_gam(chan) * od_layer_k(:,j)
       End If
     End If
  End Do

  ! k of level to space optical depths
  opdp_path_k % sun_layer(:,:) = opdp_path_k % sun_layer(:,:) + od_layer_k(:,:)

  ! k of single layer optical depths
  Do lev = nlevels,2,-1
     opdp_path_k % sun_layer(lev-1,:) = opdp_path_k % sun_layer(lev-1,:) + od_singlelayer_k(lev,:)
     opdp_path_k % sun_layer(lev,:)   = opdp_path_k % sun_layer(lev,:)   - od_singlelayer_k(lev,:)
  End Do
  opdp_path_k % sun_layer(1,:) = opdp_path_k % sun_layer(1,:) - od_singlelayer_k(1,:)


IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_transmit_9_solar_k
