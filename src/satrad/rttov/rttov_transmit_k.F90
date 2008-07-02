Subroutine rttov_transmit_k( &
 & addaerosl,       &! in
 & addclouds,       &
 & nchannels,    &! in
 & nprofiles,    &! in
 & nlevels,      &! in
 & channels,     &! in
 & lprofiles,    &! in
 & aux,            &! in
 & aux_k,          &! inout
 & coef,           &! in
 & ircld,           &
 & opdp_path,       &! inout
 & opdp_path_k,      &! inout
 & od_layer,        &! in
 & transmission,   &! in
 & transmission_k  , &
 & transmission_scatt_ir_stream  ,&! in
 & transmission_scatt_ir_stream_k,&! inout
 & tau_ref,                         & ! in
 & tau_ref_surf,                    & ! in
 & tau_surf,                        & ! in
 & tau_layer)                         ! in

! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0    01/06/2005  Marco Matricardi (ECMWF):
!            --       New routine based on rttov_transmit_k.F90.
!                     Variable trace gases, CO2, N2O,CO and CH4
!                     have been introduced for AIRS and IASI
! 1.1      06/02/2007 Removed polaristion index R Saunders
! 1.2    11/12/2007   Input also adjoint of tau_total and tau_layers since
!                     these are the external outputs of RTTOV (A Geer)
!
! Adjoint variables
! input transmission_k% tau_surf and transmission_k% tau_layer set inside integrate_k
!
! input/output aux_k 
!
! output predictors_k initialised inside rttov_k (need input
!    intent for memory allocation in calling routine)
!

Use rttov_const, Only: &
 & sensor_id_hi   ,&
 & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


Use rttov_types, Only : &
 & rttov_coef     ,&
 & opdp_path_Type   ,&
 & transmission_Type  ,&
 & transmission_scatt_ir_type ,   &
 & profile_aux,    &
 & ircld_type

Use parkind1, Only : jpim     ,jprb
Implicit None

!subroutine arguments:
Logical,                 Intent(in)    :: addaerosl
Logical,                 Intent(in)    :: addclouds
Integer(Kind=jpim),      Intent(in)    :: nchannels
Integer(Kind=jpim),      Intent(in)    :: nprofiles
Integer(Kind=jpim),      Intent(in)    :: nlevels
Integer(Kind=jpim),      Intent(in)    :: channels(nchannels)
Integer(Kind=jpim),      Intent(in)    :: lprofiles(nchannels)
Type(rttov_coef)     ,   Intent(in)    :: coef
Type(profile_aux)   ,    Intent(in)    :: aux( nprofiles )
Type(profile_aux)   ,    Intent(inout) :: aux_k( nchannels )
Type(ircld_type)   ,     Intent(in)    :: ircld
Type(opdp_path_Type),    Intent(inout) :: opdp_path     ! path  optical depths
Type(opdp_path_Type),    Intent(inout) :: opdp_path_k
Type(transmission_Type), Intent(in)    :: transmission
Type(transmission_Type), Intent(inout) :: transmission_k
type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream
type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream_k

Real(Kind=jprb), Intent(in) :: tau_ref(nlevels,nchannels)
Real(Kind=jprb), Intent(in) :: tau_ref_surf(nchannels)
Real(Kind=jprb), Intent(in) :: od_layer(nlevels,nchannels)
Real(Kind=jprb), Intent(in) :: tau_surf(nchannels)
Real(Kind=jprb), Intent(in) :: tau_layer(nlevels,nchannels)

!INTF

!local variables:
Real(Kind=jprb) :: od_layer_k(nlevels,nchannels)

Real(Kind=jprb) :: od_surf_k(nchannels)

Real(Kind=jprb) :: od_surf_ac_k(nchannels)

Real(Kind=jprb) :: od_frac_k(nchannels)
Real(Kind=jprb) :: tau_surf_k(nchannels) ! sat to surface transmission at each frequency
Real(Kind=jprb) :: tau_layer_k(nlevels,nchannels) ! sat to layer transmission at each frequency
Real(Kind=jprb) :: od_singlelayer_k(nlevels,nchannels)
Real(Kind=jprb) :: chanx , ztemp

Real(Kind=jprb),  Pointer :: debye_prof(:,:)
Real(Kind=jprb),  Pointer :: debye_prof_k(:,:)
Integer(Kind=jpim) :: lev,chan,j,ii,ist,i
Integer(Kind=jpim) :: prof,levsurf

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_K',0_jpim,ZHOOK_HANDLE)

!-----------------------------------------------------
!K of store transmittances for other streams
!-----------------------------------------------------

od_layer_k(:,:)     = 0._JPRB

tau_layer_k      (:, :) = 0.0_JPRB
od_singlelayer_k (:, :) = 0.0_JPRB
tau_surf_k       (:)    = 0.0_JPRB
od_frac_k        (:)    = 0.0_JPRB

od_surf_k        (:)    = 0.0_JPRB
od_surf_ac_k     (:)    = 0.0_JPRB

if(addaerosl.or.addclouds)then
  Do j = 1, nchannels
    prof       = lprofiles(j)       ! Profile index
    do ist=ircld%nstream(prof),0,-1

      transmission_k%tau_surf_t(ist,j)=                      &
       & transmission_k%tau_surf_t(ist,j)                  + &
       & transmission_k % tau_surf(ist,j) 

      transmission_k%od_frac_t(ist,j)=                       &
       & transmission_k%od_frac_t(ist,j)                   + &
       & transmission_k % od_sfrac(ist,j) 

      Do i=1,nlevels
        od_singlelayer_k(i,j)=od_singlelayer_k(i,j)        + &
         & transmission_k % od_singlelayer(i,ist,j) 

        transmission_scatt_ir_stream_k%opdpacl(ist,j,i)=     &
         & transmission_scatt_ir_stream_k%opdpacl(ist,j,i) + &
         & transmission_k % od_singlelayer(i,ist,j) 
      End Do

      do i=nlevels,1,-1
        if(tau_layer(i,j)>=0._jprb)then
          ztemp=exp(-transmission_scatt_ir_stream%opdpac(ist,j,i))
          tau_layer_k(i,j)=tau_layer_k(i,j)                        + &
           & transmission_k % tau_layer(i,ist,j)*ztemp
          transmission_scatt_ir_stream_k%opdpac(ist,j,i)=            &
           & transmission_scatt_ir_stream_k%opdpac(ist,j,i)        - &
           & transmission_k % tau_layer(i,ist,j)*tau_layer(i,j)*ztemp
        else
          tau_layer_k(i,j)=tau_layer_k(i,j) + transmission_k % tau_layer(i,ist,j) 
        endif
      enddo
    enddo
  End do
else
  Do j = 1, nchannels
    prof       = lprofiles(j)       ! Profile index
    do ist=ircld%nstream(prof),0,-1
      do i=nlevels,1,-1
        tau_layer_k(i,j) = tau_layer_k(i,j)+ transmission_k % tau_layer(i,ist,j)
        od_singlelayer_k(i,j) = od_singlelayer_k(i,j) + transmission_k % od_singlelayer(i,ist,j)
      enddo
      od_frac_k(j) = od_frac_k(j) - transmission_k % od_sfrac(ist,j)
      tau_surf_k(j) = tau_surf_k(j) + transmission_k % tau_surf(ist,j)
    enddo

    tau_layer_k(:,j) = tau_layer_k(:,j) + transmission_k % tau_layers(:,j) 
    transmission_k % tau_layers(:,j) = 0
    tau_surf_k(j)   = tau_surf_k(j)     + transmission_k % tau_total(j)    
    transmission_k % tau_total(j) = 0                                        

  End Do
endif

Do j = 1, nchannels
  do ist=0,ircld%nstream(prof)
    transmission_k % tau_layer(:,ist,j)      = 0.0_JPRB
    transmission_k % od_singlelayer(:,ist,j) = 0.0_JPRB
    transmission_k % tau_surf(ist,j)         = 0.0_JPRB
    transmission_k % od_sfrac(ist,j)         = 0.0_JPRB
  enddo
End Do

!---------------------------------------------------------------------------------------
!K of compute optical depth and transmittance at surface
!---------------------------------------------------------------------------------------

if(addaerosl.or.addclouds)then
  Do j = 1, nchannels
    prof  = lprofiles(j)      ! Profile index
    chan  = channels(j)
    levsurf    = aux(prof) % nearestlev_surf

    !---Loop over the streams-----------------------------------------------------------------

    do ist=ircld%nstream(prof),0,-1

      if(tau_surf(j)>=0)then
        transmission_k%tau_surf_ac(ist,j)=                    &
         & transmission_k%tau_surf_ac(ist,j)                + &
         & transmission_k%tau_surf_t(ist,j)*tau_surf(j) 
        tau_surf_k(j)=tau_surf_k(j)                         + &
         & transmission_k%tau_surf_t(ist,j)                 * &
         & transmission%tau_ref_surf_ac(ist,j) 
      else
        tau_surf_k(j)=tau_surf_k(j)                         + &
         & transmission_k%tau_surf_t(ist,j) 
      endif

      od_frac_k(j)=od_frac_k(j)                             - &
       & transmission_k%od_frac_t(ist,j) 

      transmission_k%od_frac_ac(ist,j)=                       &
       & transmission_k%od_frac_ac(ist,j)                   + &
       & transmission_k%od_frac_t(ist,j) 

      od_surf_ac_k(j)=od_surf_ac_k(j)-transmission_k%tau_surf_ac(ist,j)* &
       & transmission%tau_ref_surf_ac(ist,j) 

      aux_k(j) % pfraction_surf=aux_k(j) % pfraction_surf              + &
       & transmission_k%od_frac_ac(ist,j)                              * &
       & (transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)         - &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)) 

      transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf-1)=            &
       & transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf-1)        + &
       & transmission_k%od_frac_ac(ist,j)                              * &
       & (aux(prof) % pfraction_surf-1) 

      transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf)=              &
       & transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf)          + &
       & transmission_k%od_frac_ac(ist,j)                              * &
       & (1-aux(prof) % pfraction_surf) 

      transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf) =             &
       & transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf)          + &
       & od_surf_ac_k(j) * (1._JPRB - aux(prof) % pfraction_surf ) 

      transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf-1) =           &
       & transmission_scatt_ir_stream_k%opdpac(ist,j,levsurf-1)        + &
       & od_surf_ac_k(j) * aux(prof) % pfraction_surf 

      aux_k(j) % pfraction_surf = aux_k(j) % pfraction_surf+od_surf_ac_k(j)* &
       & (  transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)        - &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)) 

      od_surf_ac_k(j) = 0._JPRB

    enddo
  Enddo
endif

if(coef%id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  Do j = 1, nchannels
    chan       = channels(j)
    if(coef%tt_val_chn(chan)==1)then
      if(tau_ref_surf(j)<coef%tt_a0(chan))then
        tau_surf_k(j)=0._jprb
      endif
    endif
  Enddo
endif

Do j = 1, nchannels
  prof       = lprofiles(j)

  od_surf_k(j)=od_surf_k(j)+tau_surf_k(j)*tau_ref_surf(j)

  aux_k(j) % pfraction_surf=aux_k(j) % pfraction_surf                   + &
   & od_frac_k(j)*(od_layer(aux(prof) % nearestlev_surf-1,j)- &
   & od_layer(aux(prof) % nearestlev_surf,j)) 

  od_layer_k(aux(prof) % nearestlev_surf-1,j)=                            &
   & od_layer_k(aux(prof) % nearestlev_surf-1,j)                        + &
   & od_frac_k(j)*(aux(prof) % pfraction_surf-1) 

  od_layer_k(aux(prof) % nearestlev_surf  ,j)=                            &
   & od_layer_k(aux(prof) % nearestlev_surf  ,j)                        + &
   & od_frac_k(j)*(1-aux(prof) % pfraction_surf) 

  od_layer_k(aux(prof) % nearestlev_surf,j) =                             &
   & od_layer_k(aux(prof) % nearestlev_surf,j)                          + &
   & od_surf_k(j) * (1._JPRB - aux(prof) % pfraction_surf ) 

  od_layer_k(aux(prof) % nearestlev_surf-1,j) =                           &
   & od_layer_k(aux(prof) % nearestlev_surf-1,j)                        + &
   & od_surf_k(j) * aux(prof) % pfraction_surf 

  aux_k(j) % pfraction_surf = aux_k(j) % pfraction_surf + od_surf_k(j)  * &
   & (od_layer(aux(prof) % nearestlev_surf-1,j)      - &
   &  od_layer(aux(prof) % nearestlev_surf,j) ) 

  od_surf_k(j) = 0._JPRB

End Do

!-------------------------------------------
!K of assemble layer optical depths
!-------------------------------------------

if(coef%id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  Do j = 1, nchannels
    chan=channels(j)
    if(coef%tt_val_chn(chan)==1)then
      do lev=1,nlevels
        if(tau_ref(lev,j)<coef%tt_a0(chan))then
          tau_layer_k(lev,j)=0._jprb 
        endif
      enddo
    endif
  End Do
endif

Do j = 1, nchannels
  chan = channels(j)
  Do lev = 1, nlevels
    od_layer_k(lev,j) = od_layer_k(lev,j) + tau_layer_k(lev,j) * tau_ref(lev,j) 
    od_singlelayer_k(lev,j) = coef%ff_gam(chan) * od_singlelayer_k(lev,j) 
    od_layer_k(lev,j)       = coef%ff_gam(chan) * od_layer_k(lev,j)
    opdp_path_k % atm_layer(lev,j) = opdp_path_k % atm_layer(lev,j) + od_layer_k(lev,j)
  End Do
End Do

! ad of level to space optical depths
! opdp_path_k % atm_layer(:,:) = opdp_path_k % atm_layer(:,:) + od_layer_k(:,:)

! ad of single layer optical depths
Do j = 1, nchannels
  Do lev = nlevels,2,-1
    opdp_path_k % atm_layer(lev-1,j) = opdp_path_k % atm_layer(lev-1,j) + od_singlelayer_k(lev,j)
    opdp_path_k % atm_layer(lev,j)   = opdp_path_k % atm_layer(lev,j)   - od_singlelayer_k(lev,j)
  End Do
  opdp_path_k % atm_layer(1,j) = opdp_path_k % atm_layer(1,j) - od_singlelayer_k(1,j)
End Do


IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_transmit_k
