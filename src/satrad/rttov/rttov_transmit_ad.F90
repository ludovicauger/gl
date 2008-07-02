Subroutine rttov_transmit_ad(        &
 & addaerosl,                       &! in
 & addclouds,                       &! in
 & nchannels,                       &! in
 & nprofiles,                       &! in
 & nlevels,                         &! in
 & channels,                        &! in
 & lprofiles,                       &! in
 & aux,                             &! in
 & aux_ad,                          &! inout
 & coef,                            &! in
 & ircld,                           &! in
 & opdp_path,                       &! inout
 & opdp_path_ad,                    &! inout
 & od_layer,                        &! in
 & transmission,                    &! in
 & transmission_ad,                 &
 & transmission_scatt_ir_stream,    &
 & transmission_scatt_ir_stream_ad, & ! inout  
 & tau_ref,                         & ! in
 & tau_ref_surf,                    & ! in
 & tau_surf,                        & ! in
 & tau_layer)                         ! in

! Description:
! Adjoint of rttov_transmit_tl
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
!  1.1    06/02/2007  Removed polarisation R Saunders
!  1.2    11/12/2007  Input also adjoint of tau_total and tau_layers since
!                     these are the external outputs of RTTOV (A Geer)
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
 & sensor_id_hi   ,&
 & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

Use rttov_types, Only :               &
 & rttov_coef     ,               &
 & opdp_path_Type   ,&
 & transmission_Type  ,           &
 & transmission_scatt_ir_type ,   &
 & profile_aux,                   &
 & ircld_type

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
Type(ircld_type)   ,  Intent(in)    :: ircld
Type(opdp_path_Type),            Intent(inout) :: opdp_path               ! path  optical depths
Type(opdp_path_Type),            Intent(inout) :: opdp_path_ad            ! path  optical depths
Type(transmission_Type),Intent(in)   :: transmission    
Type(transmission_Type),Intent(inout):: transmission_ad  
type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream
type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream_ad
Real(Kind=jprb), Intent(in) :: tau_ref(nlevels,nchannels)
Real(Kind=jprb), Intent(in) :: tau_ref_surf(nchannels)
Real(Kind=jprb), Intent(in) :: od_layer(nlevels,nchannels)
Real(Kind=jprb), Intent(in) :: tau_surf(nchannels)
Real(Kind=jprb), Intent(in) :: tau_layer(nlevels,nchannels)

!INTF

!local variables:
Real(Kind=jprb) :: od_layer_ad(nlevels,nchannels)

Real(Kind=jprb) :: od_surf_ad(nchannels)

Real(Kind=jprb) :: od_surf_ac_ad(nchannels)

Real(Kind=jprb) :: od_frac_ad(nchannels)
Real(Kind=jprb) :: tau_surf_ad(nchannels) ! sat to surface transmission at each frequency 
Real(Kind=jprb) :: tau_layer_ad(nlevels,nchannels) ! sat to layer transmission at each frequency
Real(Kind=jprb) :: od_singlelayer_ad(nlevels,nchannels)
Real(Kind=jprb) :: chanx,ztemp

Real(Kind=jprb),  Pointer :: debye_prof(:,:)
Real(Kind=jprb),  Pointer :: debye_prof_ad(:,:)
Integer(Kind=jpim) :: lev,chan,j,levsurf,ist,i
Integer(Kind=jpim) :: prof

Integer(Kind=jpim) :: II
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_AD',0_jpim,ZHOOK_HANDLE)

!-----------------------------------------------------
!AD of store transmittances for other streams
!-----------------------------------------------------

od_layer_ad(:,:)     = 0._JPRB

tau_layer_ad      (:, :) = 0.0_JPRB
od_singlelayer_ad (:, :) = 0.0_JPRB
tau_surf_ad       (:)    = 0.0_JPRB
od_frac_ad        (:)    = 0.0_JPRB

od_surf_ad         (:)    = 0.0_JPRB
od_surf_ac_ad      (:)    = 0.0_JPRB


if(addaerosl.or.addclouds)then

  Do j = 1, nchannels
    prof       = lprofiles(j)
    do ist=ircld%nstream(prof),0,-1
      transmission_ad%tau_surf_t(ist,j)=                     &
       & transmission_ad%tau_surf_t(ist,j)                 + &
       & transmission_ad % tau_surf(ist,j) 
      transmission_ad%od_frac_t(ist,j)=                      &
       & transmission_ad%od_frac_t(ist,j)                  + &
       & transmission_ad % od_sfrac(ist,j) 
      Do i=1,nlevels
        od_singlelayer_ad(i,j)=od_singlelayer_ad(i,j)      + &
         & transmission_ad % od_singlelayer(i,ist,j) 
        transmission_scatt_ir_stream_ad%opdpacl(ist,j,i)=    &
         & transmission_scatt_ir_stream_ad%opdpacl(ist,j,i)+ &
         & transmission_ad % od_singlelayer(i,ist,j) 
      End Do
      do i=nlevels,1,-1
        if(tau_layer(i,j)>=0._jprb)then
          ztemp=exp(-transmission_scatt_ir_stream%opdpac(ist,j,i))
          tau_layer_ad(i,j)=tau_layer_ad(i,j)               + &
           & transmission_ad % tau_layer(i,ist,j)*ztemp
          transmission_scatt_ir_stream_ad%opdpac(ist,j,i)=    &
           & transmission_scatt_ir_stream_ad%opdpac(ist,j,i) - &
           & transmission_ad % tau_layer(i,ist,j) * tau_layer(i,j) * ztemp
        else
          tau_layer_ad(i,j)=tau_layer_ad(i,j)               + &
           & transmission_ad % tau_layer(i,ist,j) 
        endif
      enddo
    enddo
    do ist=0,ircld%nstream(prof)
      transmission_ad % tau_layer(:,ist,j)      = 0.0_JPRB
      transmission_ad % od_singlelayer(:,ist,j) = 0.0_JPRB
      transmission_ad % tau_surf(ist,j)         = 0.0_JPRB
      transmission_ad % od_sfrac(ist,j)         = 0.0_JPRB
    enddo
  End Do

else
  Do j = 1, nchannels
    prof       = lprofiles(j)
    do ist=ircld%nstream(prof),0,-1
      do i=nlevels,1,-1
        tau_layer_ad(i,j)      = tau_layer_ad(i,j)      + transmission_ad % tau_layer(i,ist,j)
        transmission_ad % tau_layer(i,ist,j)=0.0_JPRB
        od_singlelayer_ad(i,j) = od_singlelayer_ad(i,j) + transmission_ad % od_singlelayer(i,ist,j)
        transmission_ad % od_singlelayer(i,ist,j)=0.0_JPRB
      enddo
    enddo
    do ist=ircld%nstream(prof),0,-1
      od_frac_ad(j)          = od_frac_ad(j)          - transmission_ad % od_sfrac(ist,j)
      transmission_ad % od_sfrac(ist,j)=0.0_JPRB
      tau_surf_ad(j)         = tau_surf_ad(j)         + transmission_ad % tau_surf(ist,j)
      transmission_ad % tau_surf(ist,j)=0.0_JPRB
    enddo

    tau_layer_ad(:,j) = tau_layer_ad(:,j) + transmission_ad % tau_layers(:,j) 
    transmission_ad % tau_layers(:,j) = 0
    tau_surf_ad(j)   = tau_surf_ad(j)     + transmission_ad % tau_total(j)    
    transmission_ad % tau_total(j) = 0                                        

  End Do

endif
!---------------------------------------------------------------------------------------
!AD of compute optical depth and transmittance at surface
!---------------------------------------------------------------------------------------

if(addaerosl.or.addclouds)then
  Do j = 1, nchannels
    prof       = lprofiles(j)
    levsurf    = aux(prof) % nearestlev_surf

    !---Loop over the streams-----------------------------------------------------------------
    do ist=ircld%nstream(prof),0,-1
      if(tau_surf(j)>=0)then
        transmission_ad%tau_surf_ac(ist,j)=                       &
         & transmission_ad%tau_surf_ac(ist,j)                   + &
         & transmission_ad%tau_surf_t(ist,j)*tau_surf(j) 
        tau_surf_ad(j)=tau_surf_ad(j)                           + &
         & transmission_ad%tau_surf_t(ist,j)                    * &
         & transmission%tau_ref_surf_ac(ist,j) 
      else
        tau_surf_ad(j)=tau_surf_ad(j)                           + &
         & transmission_ad%tau_surf_t(ist,j) 
      endif

      od_frac_ad(j)=od_frac_ad(j)                               - &
       & transmission_ad%od_frac_t(ist,j) 

      transmission_ad%od_frac_ac(ist,j)=                          &
       & transmission_ad%od_frac_ac(ist,j)                      + &
       & transmission_ad%od_frac_t(ist,j) 

      od_surf_ac_ad(j)=od_surf_ac_ad(j)-transmission_ad%tau_surf_ac(ist,j)   * &
       & transmission%tau_ref_surf_ac(ist,j)  

      aux_ad(prof) % pfraction_surf=aux_ad(prof) % pfraction_surf      + &
       & transmission_ad%od_frac_ac(ist,j)                             * &
       & (transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)         - &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)) 


      transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf-1)=           &
       & transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf-1)       + &
       & transmission_ad%od_frac_ac(ist,j)                             * &
       & (aux(prof) % pfraction_surf-1) 

      transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf)=             &
       & transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf)         + &
       & transmission_ad%od_frac_ac(ist,j)                             * &
       & (1-aux(prof) % pfraction_surf) 

      transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf) =            &
       & transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf)         + &
       & od_surf_ac_ad(j) * (1._JPRB - aux(prof) % pfraction_surf ) 

      transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf-1) =          &
       & transmission_scatt_ir_stream_ad%opdpac(ist,j,levsurf-1)       + &
       & od_surf_ac_ad(j) * aux(prof) % pfraction_surf 

      aux_ad(prof) % pfraction_surf = aux_ad(prof) % pfraction_surf+od_surf_ac_ad(j) * &
       & (  transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)       - &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)) 

      od_surf_ac_ad(j) = 0._JPRB    

    enddo
  Enddo
endif

if(coef%id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  Do j = 1, nchannels
    chan       = channels(j) 
    if(coef%tt_val_chn(chan)==1)then
      if(tau_ref_surf(j)<coef%tt_a0(chan))then
        tau_surf_ad(j)=0._jprb
      endif
    endif
  Enddo
endif

Do j = 1, nchannels
  prof       = lprofiles(j)
  od_surf_ad(j)=od_surf_ad(j)+tau_surf_ad(j)*tau_ref_surf(j)

  aux_ad(prof) % pfraction_surf=aux_ad(prof) % pfraction_surf           + &
   & od_frac_ad(j)*(od_layer(aux(prof)%nearestlev_surf-1,j)             - &
   & od_layer(aux(prof) % nearestlev_surf,j)) 

  od_layer_ad(aux(prof) % nearestlev_surf-1,j)=                           &
   & od_layer_ad(aux(prof) % nearestlev_surf-1,j)                       + &
   & od_frac_ad(j)*(aux(prof) % pfraction_surf-1) 

  od_layer_ad(aux(prof) % nearestlev_surf  ,j)=                           &
   & od_layer_ad(aux(prof) % nearestlev_surf  ,j)                       + &
   & od_frac_ad(j)*(1-aux(prof) % pfraction_surf) 

  od_layer_ad(aux(prof) % nearestlev_surf,j) =                            &
   & od_layer_ad(aux(prof) % nearestlev_surf,j)                         + &
   & od_surf_ad(j) * (1._JPRB - aux(prof) % pfraction_surf )  

  od_layer_ad(aux(prof) % nearestlev_surf-1,j) =                          &
   & od_layer_ad(aux(prof) % nearestlev_surf-1,j)                       + &
   & od_surf_ad(j) * aux(prof) % pfraction_surf  

  aux_ad(prof) % pfraction_surf = aux_ad(prof) % pfraction_surf + od_surf_ad(j)      * &
   & (od_layer(aux(prof) % nearestlev_surf-1,j)       - &
   & od_layer(aux(prof) % nearestlev_surf,j) )  

  od_surf_ad(j) = 0._JPRB
End Do

!-------------------------------------------
!AD of assemble layer optical depths
!-------------------------------------------

if(coef%id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  do j=1, nchannels
    chan=channels(j)
    if(coef%tt_val_chn(chan)==1)then
      do lev=1,nlevels
        if(tau_ref(lev,j)<coef%tt_a0(chan))then
          !             tau_layer_ad(lev,j)=0
          tau_layer_ad(lev,j)=0._JPRB
        endif
      enddo
    endif
  enddo
endif

! ad of tau_layer_tl
Do j = 1, nchannels
  Do lev = 1, nlevels
    od_layer_ad(lev,j) = od_layer_ad(lev,j) + tau_layer_ad(lev,j) * tau_ref(lev,j)
    !   End Do
    ! End Do

    ! ad of gamma correction
    ! Do j = 1, nchannels
    !    Do lev = 1, nlevels
    chan = channels(j)
    od_singlelayer_ad(lev,j) = coef%ff_gam(chan) * od_singlelayer_ad(lev,j)
    od_layer_ad(lev,j)       = coef%ff_gam(chan) * od_layer_ad(lev,j)
    opdp_path_ad % atm_layer(lev,j) = opdp_path_ad % atm_layer(lev,j) + od_layer_ad(lev,j)
  End Do
End Do

! ad of level to space optical depths
! opdp_path_ad % atm_layer(:,:) = opdp_path_ad % atm_layer(:,:) + od_layer_ad(:,:)

! ad of single layer optical depths
Do j = 1, nchannels
  Do lev = nlevels,2,-1
    opdp_path_ad % atm_layer(lev-1,j) = opdp_path_ad % atm_layer(lev-1,j) + od_singlelayer_ad(lev,j)
    opdp_path_ad % atm_layer(lev,j)   = opdp_path_ad % atm_layer(lev,j)   - od_singlelayer_ad(lev,j)
  End Do
  opdp_path_ad % atm_layer(1,j) = opdp_path_ad % atm_layer(1,j) - od_singlelayer_ad(1,j)
End Do

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_AD',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_transmit_ad
