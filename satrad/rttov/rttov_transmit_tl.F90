Subroutine rttov_transmit_tl( &
 & addaerosl,                       &! in
 & addclouds,                       &! in
 & nchannels,                       &! in
 & nprofiles,                       &! in
 & nlevels,                         &! in
 & channels,                        &! in
 & lprofiles,                       &! in
 & aux,                             &! in
 & aux_tl,                          &! in
 & coef,                            &! in
 & ircld,                           &! in
 & opdp_path,                       &! inout
 & opdp_path_tl,                    &! inout
 & od_layer,                        &! in
 & transmission,                    &! in
 & transmission_tl,                 &! inout
 & transmission_scatt_ir_stream,    &! inout
 & transmission_scatt_ir_stream_tl, &! inout 
 & tau_ref,                         &! in
 & tau_ref_surf,                    &! in
 & tau_surf,                        &! in
 & tau_layer)                        ! in
!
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
!  1.1    29/01/2007  Removed polarisation R Saunders
!  1.2    11/12/2007  Return also TL of tau_total and tau_layers since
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
 & sensor_id_mw   ,& 
 & min_tau        ,   &
 & min_od
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

Use rttov_types, Only : &
 & rttov_coef     ,&
 & opdp_path_Type   ,&
 & transmission_Type  ,&
 & transmission_scatt_ir_type       ,   &
 & profile_aux ,   &
 & ircld_type

Use parkind1, Only : jpim     ,jprb
Implicit None

!subroutine arguments:
Logical,                         Intent(in)    :: addaerosl
Logical,                         Intent(in)    :: addclouds
Integer(Kind=jpim),              Intent(in)    :: nchannels
Integer(Kind=jpim),              Intent(in)    :: nprofiles
Integer(Kind=jpim),              Intent(in)    :: channels(nchannels)
Integer(Kind=jpim),              Intent(in)    :: nlevels
Integer(Kind=jpim),              Intent(in)    :: lprofiles(nchannels)
Type(rttov_coef),                Intent(in)    :: coef
Type(profile_aux),               Intent(in)    :: aux( nprofiles )
Type(profile_aux),               Intent(in)    :: aux_tl( nprofiles )
Type(ircld_type),                Intent(in)    :: ircld
Type(opdp_path_Type),            Intent(inout) :: opdp_path               ! path  optical depths
Type(opdp_path_Type),            Intent(inout) :: opdp_path_tl            ! path  optical depths
Type(transmission_Type),         Intent(in)    :: transmission
Type(transmission_Type),         Intent(inout) :: transmission_tl
type(transmission_scatt_ir_type),Intent(inout) :: transmission_scatt_ir_stream
type(transmission_scatt_ir_type),Intent(inout) :: transmission_scatt_ir_stream_tl

Real(Kind=jprb),                 Intent(in)    :: tau_ref(nlevels,nchannels)
Real(Kind=jprb),                 Intent(in)    :: tau_ref_surf(nchannels)
Real(Kind=jprb),                 Intent(in)    :: od_layer(nlevels,nchannels)
Real(Kind=jprb),                 Intent(in)    :: tau_layer(nlevels,nchannels)
Real(Kind=jprb),                 Intent(in)    :: tau_surf(nchannels)

!INTF

!local variables:
Real(Kind=jprb) :: od_layer_tl(nlevels,nchannels)

Real(Kind=jprb) :: od_surf_tl(nchannels)

Real(Kind=jprb) :: od_surf_ac_tl(nchannels)

Real(Kind=jprb) :: od_frac_tl(nchannels)
Real(Kind=jprb) :: tau_surf_tl(nchannels)              ! sat to surface transmission at each frequency 
Real(Kind=jprb) :: tau_layer_tl(nlevels,nchannels)     ! sat to layer transmission at each frequency
Real(Kind=jprb) :: od_singlelayer_tl(nlevels,nchannels)
Real(Kind=jprb) :: chanx, ztemp

Real(Kind=jprb),  Pointer :: debye_prof(:,:)
Real(Kind=jprb),  Pointer :: debye_prof_tl(:,:)
Integer(Kind=jpim) :: lev,chan,j,levsurf
Integer(Kind=jpim) :: prof

Integer(Kind=jpim) :: ii,ist,i
Real(Kind=jprb) :: t1,t2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_TL',0_jpim,ZHOOK_HANDLE)
!--------------------------------------------------------------
!1. Assemble layer optical depths
!--------------------------------------------------------------

! - optical depths here are negative except for od_singlelayer
! - in rttov_opdep, already checked that values are sensible

! single layer optical depths - local variable
Do j = 1, nchannels
  od_singlelayer_tl(1,j)      = -opdp_path_tl % atm_layer(1,j)
  Do lev = 2, nlevels
    od_singlelayer_tl(lev,j) =  -(opdp_path_tl % atm_layer(lev,j) -  opdp_path_tl % atm_layer(lev-1,j))
  End Do
End Do

! level to space optical depths - local variable
! od_layer_tl(:,:) = opdp_path_tl % atm_layer(:,:)

! gamma correction of local variables
Do j = 1, nchannels
  chan=channels(j)
  Do lev = 1, nlevels
    od_layer_tl(lev,j)       = coef%ff_gam(chan) * opdp_path_tl % atm_layer(lev,j)
    od_singlelayer_tl(lev,j) = coef%ff_gam(chan) * od_singlelayer_tl(lev,j)
    ! associated transmittance
    tau_layer_tl(lev,j) = od_layer_tl(lev,j) * tau_ref(lev,j)
  End Do
End Do


if(coef%id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  do j=1, nchannels
    chan=channels(j)
    if(coef%tt_val_chn(chan)==1)then
      do lev=1,nlevels
        if(tau_ref(lev,j)<coef%tt_a0(chan))then
          tau_layer_tl(lev,j)=0._jprb
        endif
      enddo
    endif
  enddo
endif

!----------------------------------------------------------------------------------------
!2. Compute optical depth and transmittance at surface
!----------------------------------------------------------------------------------------

Do j = 1, nchannels
  prof       = lprofiles(j)
  chan       = channels(j)
  levsurf    = aux(prof) % nearestlev_surf

  od_surf_tl(j) = od_layer_tl(aux(prof) % nearestlev_surf,j)          + &
   & aux_tl(prof) % pfraction_surf                  * &
   & (od_layer(aux(prof) % nearestlev_surf-1,j) - &
   & od_layer(aux(prof) % nearestlev_surf,j) )+ &
   & aux(prof) % pfraction_surf                       * &
   & (  od_layer_tl(aux(prof) % nearestlev_surf-1,j)  - &
   & od_layer_tl(aux(prof) % nearestlev_surf  ,j) )  

  od_frac_tl(j)=aux_tl(prof) % pfraction_surf                       * &
   & (od_layer(aux(prof) % nearestlev_surf-1,j)- &
   & od_layer(aux(prof) % nearestlev_surf,j))+ &
   & od_layer_tl(aux(prof) % nearestlev_surf-1,j) * &
   & (aux(prof) % pfraction_surf-1)               + &
   & od_layer_tl(aux(prof) % nearestlev_surf  ,j) * &
   & (1-aux(prof) % pfraction_surf) 

  ! associated transmittance
  tau_surf_tl(j) = od_surf_tl(j) * tau_ref_surf(j)
End Do

if(coef%id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  Do j = 1, nchannels
    chan       = channels(j)
    if(coef%tt_val_chn(chan)==1)then
      if(tau_ref_surf(j)<coef%tt_a0(chan))then
        tau_surf_tl(j)=0._jprb
      endif
    endif
  End Do
endif

!---Loop over the streams-----------------------------------------------------------------

if(addaerosl.or.addclouds)then
  Do j = 1, nchannels
    prof       = lprofiles(j)
    levsurf    = aux(prof) % nearestlev_surf

    do ist=0,ircld%nstream(prof)

      od_surf_ac_tl(j)=transmission_scatt_ir_stream_tl%opdpac(ist,j,levsurf)      + &
       & aux(prof) % pfraction_surf                                            * &
       & (transmission_scatt_ir_stream_tl%opdpac(ist,j,levsurf-1)              - &
       & transmission_scatt_ir_stream_tl%opdpac(ist,j,levsurf))                + &
       & aux_tl(prof) % pfraction_surf                                         * &
       & (transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)                 - &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)) 

      transmission_tl%od_frac_ac(ist,j)=aux_tl(prof) % pfraction_surf        * &
       & (transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)                 - &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf))                   + &
       & transmission_scatt_ir_stream_tl%opdpac(ist,j,levsurf-1)               * &
       & (aux(prof) % pfraction_surf-1)                                        + &
       & transmission_scatt_ir_stream_tl%opdpac(ist,j,levsurf)                 * &
       & (1-aux(prof) % pfraction_surf) 

      transmission_tl%tau_surf_ac(ist,j)  = -od_surf_ac_tl(j)                * &
       & transmission%tau_ref_surf_ac(ist,j) 

      transmission_tl%od_frac_t(ist,j)       =                                 &
       & -od_frac_tl(j)+transmission_tl%od_frac_ac(ist,j) 

      if(tau_surf(j)>=0)then
        transmission_tl%tau_surf_t(ist,j)    = tau_surf_tl(j)         * &
         & transmission%tau_ref_surf_ac(ist,j)+ tau_surf(j)    * &
         & transmission_tl%tau_surf_ac(ist,j) 
      else
        transmission_tl%tau_surf_t(ist,j)    = tau_surf_tl(j)
      endif
    enddo
  End Do
endif
!-----------------------------------------------------------------------------------------


!---------------------------------------------------------------------------------------
!3. Store transmittances for other streams
!---------------------------------------------------------------------------------------

if(addaerosl.or.addclouds)then
  Do j = 1, nchannels
    prof  = lprofiles(j)
    do ist=0,ircld%nstream(prof)
      do i=1,nlevels
        if(tau_layer(i,j)>=0._jprb)then
          ztemp=exp(-transmission_scatt_ir_stream%opdpac(ist,j,i))
          transmission_tl % tau_layer(i,ist,j) =                        &
           & tau_layer_tl(i,j)                                        * &
           & ztemp                                                    - &
           & tau_layer(i,j)                                           * &
           & transmission_scatt_ir_stream_tl%opdpac(ist,j,i)          * &
           & ztemp
        else
          transmission_tl % tau_layer(i,ist,j) = tau_layer_tl(i,j)
        endif
        transmission_tl % od_singlelayer(i,ist,j) =                     &
         & od_singlelayer_tl(i,j)                                     + &
         & transmission_scatt_ir_stream_tl%opdpacl(ist,j,i) 
      enddo
    enddo
    do ist=0,ircld%nstream(prof)
      transmission_tl % od_sfrac(ist,j)         =                       &
       & transmission_tl%od_frac_t(ist,j) 
      transmission_tl % tau_surf(ist,j)         =                       &
       & transmission_tl%tau_surf_t(ist,j) 
    enddo
  End Do
else
  Do j = 1, nchannels
    prof  = lprofiles(j)
    transmission_tl % tau_total(j)    = tau_surf_tl(j)    
    transmission_tl % tau_layers(:,j) = tau_layer_tl(:,j) 
    do ist=0,ircld%nstream(prof)
      Do i = 1, nlevels
        transmission_tl % tau_layer(i,ist,j)      = tau_layer_tl(i,j)
        transmission_tl % od_singlelayer(i,ist,j) = od_singlelayer_tl(i,j)
      EndDo
    enddo
    do ist=0,ircld%nstream(prof)
      transmission_tl % tau_surf(ist,j)         = tau_surf_tl(j)
      transmission_tl % od_sfrac(ist,j)         = -od_frac_tl(j)
    enddo
  End Do
endif

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT_TL',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_transmit_tl
