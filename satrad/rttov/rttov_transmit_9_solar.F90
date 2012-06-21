
Subroutine rttov_transmit_9_solar( &
      & addaerosl,            &
      & addclouds,            &
      & nchannels,            &! in
      & nprofiles,            &! in
      & nlevels,              &! in
      & channels,             &! in
      & lprofiles,            &! in
      & profiles,             &! in    ! for solar switch 
      & aux,                  &! in
      & coef,                 &! in
      & raytracing  ,         &! in
      & ircld,                &! in
      & opdp_path,            &! out
      & odsun_layer,          & !out
      & odsun_singlelayer,    & !out
      & od_frac,              & !out
      & transmission,         &! out
      & transmission_scatt_ir_stream,& !out
      & tausun_ref,           & !out
      & tausun_ref_surf,      & !out
      & tausun_surf,          & !out
      & tausun_layer)           !out
  !
  ! Description:
  !  To calculate optical depths for a number of channels
  !  and profiles from every pressure level to space.
  ! To interpolate optical depths on to levels of radiative transfer model
  ! (which, at present, entails only surface transmittance, as
  ! other optical depths are on *rt* levels) and to convert
  ! optical depths to transmittances.
  !
  ! Code based on OPDEP and RTTAU from previous versions of RTTOV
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
  !            --       New routine based on rttov_transmit.F90.
  !                     Variable trace gases, CO2, N2O,CO and CH4
  !                     have been introduced for AIRS and IASI
  !  1.1    29/01/2007  Modified to remove polarisation (R Saunders)
  !  1.2    28/08/2007  Optimised (D. Salmond)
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
        & sensor_id_mw   ,&
        & max_optical_depth  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only :     &
        & rttov_coef         ,&
        & opdp_path_Type     ,&
        & transmission_Type  ,&
        & transmission_scatt_ir_type       ,   &
        & profile_aux        ,&
        & ircld_type         ,&
        & raytracing_type    ,&
        & profile_Type  

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Logical,             Intent(in)    :: addaerosl
  Logical,             Intent(in)    :: addclouds
  Integer(Kind=jpim),     Intent(in)    :: nchannels                               ! Number of output radiances
  Integer(Kind=jpim),     Intent(in)    :: nprofiles                               ! Number of profiles
  Integer(Kind=jpim),     Intent(in)    :: nlevels                                 ! Number of pressure levels
  Integer(Kind=jpim),     Intent(in)    :: channels(nchannels)                     ! Channel indices
  Integer(Kind=jpim),     Intent(in)    :: lprofiles(nchannels)                    ! Profiles indices
  Type(rttov_coef),       Intent(in)    :: coef                                    ! Coefficients
  Type(opdp_path_Type),Intent(inout) :: opdp_path
  Type(transmission_Type),Intent(inout) :: transmission               ! Transmittances and single-layer od
  type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream
  Type(profile_aux),      Intent(in)    :: aux( nprofiles )                        ! auxillary profiles informations
  Type(profile_Type),     Intent(in)    :: profiles(nprofiles)                     ! Atmospheric profiles
  Type(ircld_type)                      :: ircld
  Type(raytracing_type),intent(in)      :: raytracing
  Real(Kind=jprb),Intent(out) :: odsun_layer(nlevels,nchannels)        ! sat to layer optical depth
  Real(Kind=jprb),Intent(out) :: odsun_singlelayer(nlevels,nchannels)  ! sat to layer optical depth
  Real(Kind=jprb),Intent(out) :: od_frac(nchannels)
  Real(Kind=jprb),Intent(out) :: tausun_ref_surf(nchannels)                    ! sat to surface transmittance 
  Real(Kind=jprb),Intent(out) :: tausun_ref(nlevels,nchannels)                 ! sat to layer transmittance 
  Real(Kind=jprb),Intent(out) :: tausun_layer(nlevels,nchannels)           ! sat to layer transmittance
  Real(Kind=jprb),Intent(out) :: tausun_surf(nchannels)                    ! sat to surface transmittance 

!INTF

  !local variables:
  Real(Kind=jprb) :: od_surf_ac(nchannels)
  Real(Kind=jprb) :: opticaldepth(nlevels,nchannels)       ! raw layer optical depth 
  Real(Kind=jprb) :: od_surf(nchannels)                    ! sat to surface optical depth 
  Real(Kind=jprb) :: od_layer(nlevels,nchannels)           ! sat to layer optical depth
  Real(Kind=jprb) :: od_singlelayer(nlevels,nchannels)     ! sat to layer optical depth 
  Real(Kind=jprb) :: opdp_ref(nlevels,nchannels)              ! layer optical depth 
  Real(Kind=jprb) :: chanx
  Real(Kind=jprb),  Pointer :: debye_prof(:,:)                ! pointer on Debye profiles
  Integer(Kind=jpim) :: lev, chan,j, prof, ist     ! loop variables

  ! cloud liquid water local variables
  Real(Kind=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  Real(Kind=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  Real(Kind=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  Real(Kind=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
  Integer(Kind=jpim) :: ii,i,levsurf
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR',0_jpim,ZHOOK_HANDLE)

  !--------------------------------------------------------------
  !1. Assemble layer optical depths and convert to transmittances
  !--------------------------------------------------------------

  ! - optical depths here are negative except for od_singlelayer
  ! - in rttov_opdep, already checked that values are sensible
  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then
        od_singlelayer(1,j) = -opdp_path % sun_layer(1,j)
        do i=2,nlevels
          od_singlelayer(i,j) = -(opdp_path % sun_layer(i,j) -  opdp_path % sun_layer(i-1,j))
        enddo
      endif 
    endif
  enddo

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          od_layer(1,j) = opticaldepth(1,j)
            Do i = 1, nlevels
              od_layer(i,j) = opdp_path % sun_layer(i,j)
            End Do
        Endif
      Endif
  Enddo

  Do j = 1, nchannels
     chan = channels(j)
     prof = lprofiles(j)
       if(profiles(prof)%addsolar)then
         if(coef%ss_val_chn(chan)==1)then
           od_layer(:,j) = coef%ff_gam(chan) * od_layer(:,j)
           od_singlelayer(:,j) = coef%ff_gam(chan) * od_singlelayer(:,j)
         End if
       End if
  End Do

  ! On some computers when optical depth is too thick
  ! there is an underflow during the conversion in
  ! transmittances. In that case uncomment following line
  ! and the declaration statement of max_optical_depth

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          do i=1,nlevels
            od_layer(i,j) = Max(od_layer(i,j),-max_optical_depth)
          enddo
        endif
      endif
  enddo

  do j=1, nchannels
    chan=channels(j)
    prof = lprofiles(j)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          do i=1,nlevels
            tausun_layer(i,j) = Exp(od_layer(i,j))
            tausun_ref(i,j) = tausun_layer(i,j) 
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
              if(tausun_layer(lev,j)<coef%tt_a0(chan))then
                tausun_layer(lev,j)=coef%tt_a1(chan)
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
     chan       = channels(j)
     prof       = lprofiles(j)
     levsurf    = aux(prof) % nearestlev_surf

     if(profiles(prof)%addsolar)then
       if(coef%ss_val_chn(chan)==1)then

         od_surf(j) = od_layer(levsurf,j)              + &
                      & aux(prof) % pfraction_surf     * &
                      & (od_layer(levsurf-1,j)         - &
                      & od_layer(levsurf  ,j)) 

         od_frac(J)=(aux(prof) % pfraction_surf-1)     * &
                    & od_layer(levsurf-1,j)            + &
                    & (1-aux(prof) % pfraction_surf)   * &
                    & od_layer(levsurf,j) 

         tausun_surf(j)        = Exp(od_surf(j))
         tausun_ref_surf(j)    = tausun_surf(j)
         if(coef%tt_val_chn(chan)==1)then
           if(tausun_surf(j)<coef%tt_a0(chan))then
             tausun_surf(j)=coef%tt_a1(chan)
           endif
         endif

!---Loop over the streams-----------------------------------------------------------------

         if(addaerosl.or.addclouds)then
           do ist=0,ircld%nstream(prof)
             od_surf_ac(j) =                                                             &
               & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf)                   + &
               & aux(prof) % pfraction_surf                                              * &
               & (transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)                - &
               & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf  )) 

             transmission%odsun_frac_ac(ist,J)=                                     &
               & (aux(prof) % pfraction_surf-1)                                          * &
               & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf-1)                 + &
               & (1-aux(prof) % pfraction_surf)                                          * &
               & transmission_scatt_ir_stream%opdpacsun(ist,j,levsurf) 

             transmission%tau_surf_acsun(ist,j) = Exp(-od_surf_ac(j))

             transmission%tau_ref_surf_acsun(ist,j)=                                &
               & transmission%tau_surf_acsun(ist,j) 

             transmission%odsun_frac_t(ist,J)      =                                &
                & (-od_frac(j)                                                      + &
                & transmission%odsun_frac_ac(ist,J))                                * &
                & raytracing%pathsun(levsurf,prof)                                      / &
                & (raytracing%pathsun(levsurf,prof)                                     + &
                & raytracing%pathsat(levsurf,prof)) 

             if(tausun_surf(j)>=0)then
               transmission%tausun_surf_t(ist,j) =tausun_surf(j)             * &
                 & transmission%tau_surf_acsun(ist,J) 
             else
               transmission%tausun_surf_t(ist,j) =tausun_surf(j)
             endif

             transmission%tausun_ref_surf_t(ist,j) =                                &
                 & transmission%tausun_surf_t(ist,j) 
            
           enddo
         endif
!-----------------------------------------------------------------------------------------
       End if
     End if
  
  End Do

  !---------------------------------------------------------------------------------------
  !3. Store transmittances for other streams
  !---------------------------------------------------------------------------------------
  
  Do j = 1, nchannels
     prof       = lprofiles(j)                  ! Profile index
     chan       = channels(j)
       if(profiles(prof)%addsolar)then
         if(coef%ss_val_chn(chan)==1)then
           do ist=0,ircld%nstream(prof)
             transmission % tausun_layer(:,ist,j)      = 1.0_JPRB
             transmission % tausun_surf(ist,j)         = 1.0_JPRB
             transmission % odsun_singlelayer(:,ist,j) = 1.0_JPRB
             transmission % odsun_sfrac(ist,j)         = 1.0_JPRB
           enddo
           odsun_layer(:,j) = 0.0_JPRB
           odsun_singlelayer(:,j) = 0.0_JPRB
           opdp_ref(:,j) = 0.0_JPRB

               do ist=0,ircld%nstream(prof)
                 if(addaerosl.or.addclouds)then
                   do i=1,nlevels
                     if(tausun_layer(i,j)>=0)then
                       transmission % tausun_layer(i,ist,j) =                            &
                             & tausun_layer(i,j)                                 * &
                          & exp(-transmission_scatt_ir_stream%opdpacsun(ist,j,i)) 
                     else
                       transmission % tausun_layer(i,ist,j) = tausun_layer(i,j) 
                     endif
                   enddo
                   transmission % tausun_surf(ist,j) = transmission %tausun_surf_t(ist,j) 
                   transmission % odsun_sfrac(ist,j) = transmission%odsun_frac_t(ist,J) 

                   do i=1,nlevels
                     transmission % odsun_singlelayer(i,ist,j)=                          &
                        & (od_singlelayer(i,j)                     + &
                        & transmission_scatt_ir_stream%opdpaclsun(ist,j,i))           * &
                        & raytracing%pathsun(i,prof)                                    / &
                        & (raytracing%pathsun(i,prof)+raytracing%pathsat(i,prof)) 


                     transmission_scatt_ir_stream%opdpext(ist,j,i)=                 &
                          & od_singlelayer(i,j)                                 + &
                          & transmission_scatt_ir_stream%opdpabs(ist,j,i)             + &
                          & transmission_scatt_ir_stream%opdpsca(ist,j,i) 

                     if(transmission_scatt_ir_stream%opdpext(ist,j,i)                 &
                                                             & /=0._jprb)then 
                       transmission_scatt_ir_stream%ssa(ist,j,i)                    = &
                         & transmission_scatt_ir_stream%opdpsca(ist,j,i)              / &
                         & transmission_scatt_ir_stream%opdpext(ist,j,i) 
                     endif
                   enddo

                   odsun_layer(:,j) = od_layer(:,j)
                   odsun_singlelayer(:,j) = od_singlelayer(:,j) 

                 else

                   transmission % tausun_layer(:,ist,j) = tausun_layer(:,j) 
                   transmission % tausun_surf(ist,j)    = tausun_surf(j) 
                   odsun_layer(:,j) = od_layer(:,j) 
                   odsun_singlelayer(:,j) = od_singlelayer(:,j) 

                 endif
               enddo
             End If
         Endif
  End Do
IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_9_SOLAR',1_jpim,ZHOOK_HANDLE)
End Subroutine rttov_transmit_9_solar
