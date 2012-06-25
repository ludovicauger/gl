!
Subroutine rttov_transmit(       &
 & addaerosl,       &! in
 & addclouds,       &! in
 & nchannels,       &! in
 & nprofiles,       &! in
 & nlevels,         &! in
 & channels,        &! in
 & lprofiles,       &! in
 & aux,             &! in
 & coef,            &! in
 & ircld,           &! in
 & opdp_path,       &! out
 & od_layer,        &! out
 & transmission,    &! out
 & transmission_scatt_ir_stream, & ! out
 & tau_ref,         &! out  
 & tau_ref_surf,    &! out  
 & tau_surf,        &! out  
 & tau_layer)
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
!  1.1    29/01/2007  Removed polarisation R Saunders
!  1.2    22/08/2007  Optimised (D Salmond)
!  1.3    04/06/2008  Fix od_frac and od_frac_ac calculation near surface level (PB PM)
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
 & max_optical_depth ,& 
 & min_tau        ,   &
 & min_od
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! Imported Type Definitions:
Use rttov_types, Only :            &
 & rttov_coef     ,            &
 & opdp_path_Type  ,        &
 & transmission_Type  ,        &
 & transmission_scatt_ir_type, &
 & profile_aux,                &
 & ircld_type,                 &
 & profile_Type  

Use parkind1, Only : jpim     ,jprb
Implicit None

!subroutine arguments:
Logical,             Intent(in)    :: addaerosl
Logical,             Intent(in)    :: addclouds
Integer(Kind=jpim),               Intent(in)    :: nchannels                  ! Number of output radiances
Integer(Kind=jpim),               Intent(in)    :: nprofiles                  ! Number of profiles
Integer(Kind=jpim),               Intent(in)    :: nlevels                    ! Number of pressure levels
Integer(Kind=jpim),               Intent(in)    :: channels(nchannels)     ! Channel indices
Integer(Kind=jpim),               Intent(in)    :: lprofiles(nchannels)    ! Profiles indices
Type(rttov_coef),                 Intent(in)    :: coef                       ! Coefficients
Type(opdp_path_Type),             Intent(inout) :: opdp_path 
Type(transmission_Type),          Intent(inout) :: transmission               ! Transmittances and single-layer od
type(transmission_scatt_ir_type) ,intent(inout) :: transmission_scatt_ir_stream
Type(profile_aux),                Intent(in)    :: aux( nprofiles )           ! auxillary profiles informations
Type(ircld_type)                                :: ircld
Real(Kind=jprb),Intent(out)   :: tau_ref(nlevels,nchannels)
Real(Kind=jprb),Intent(out)   :: tau_ref_surf(nchannels)
Real(Kind=jprb),Intent(out)   :: od_layer(nlevels,nchannels)      ! sat to layer optical depth
Real(Kind=jprb),Intent(out)   :: tau_layer(nlevels,nchannels)     ! sat to layer transmittance
Real(Kind=jprb),Intent(out)   :: tau_surf(nchannels)              ! sat to surfacetransmittance 


!INTF

!local variables:
Real(Kind=jprb) :: opticaldepth(nlevels,nchannels)       ! raw layer optical depth 
Real(Kind=jprb) :: od_surf(nchannels)                    ! sat to surface optical depth 
Real(Kind=jprb) :: od_surf_ac
Real(Kind=jprb) :: od_frac(nchannels)
Real(Kind=jprb) :: od_singlelayer(nlevels,nchannels)! sat to layer optical depth 
Real(Kind=jprb) :: chanx
Real(Kind=jprb),  Pointer :: debye_prof(:,:)                ! pointer on Debye profiles
Integer(Kind=jpim) :: lev, chan,j, prof, ist, klevels     ! loop variables

! cloud liquid water local variables
Real(Kind=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
Real(Kind=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
Real(Kind=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
Real(Kind=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
Integer(Kind=jpim) :: ii,i,levsurf
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT',0_jpim,ZHOOK_HANDLE)


!--------------------------------------------------------------
!1. Assemble layer optical depths and convert to transmittances
!--------------------------------------------------------------

! - optical depths here are negative except for od_singlelayer
! - in rttov_opdep, already checked that value of opticaldepth is sensible

! single layer optical depths local variable
Do j = 1, nchannels
  od_singlelayer(1,j) = -opdp_path % atm_layer(1,j)
  Do lev =2, nlevels
    od_singlelayer(lev,j) = -(opdp_path % atm_layer(lev,j) - opdp_path % atm_layer(lev-1,j))
  End Do
End Do

! level to space optical depths - local variable
! Do j = 1, nchannels
!   Do lev = 1, nlevels
!     od_layer(lev,j) = opdp_path % atm_layer(lev,j)
!   End Do
! End Do

! Introduce klevels to stop NEC compiler merging next 2 loops
klevels=nlevels

! gamma correction of local variables
Do j = 1, nchannels
  Do lev = 1, klevels
    od_layer(lev,j) = opdp_path % atm_layer(lev,j)
    od_layer(lev,j)        = coef%ff_gam(channels(j)) * od_layer(lev,j)
    od_singlelayer(lev,j)  = coef%ff_gam(channels(j)) * od_singlelayer(lev,j)
  End Do
End Do

! On some computers when optical depth is too thick
! there is an underflow during the conversion in
! transmittances. In that case uncomment following line
! and the declaration statement of max_optical_depth

!cdir NODEP
!cdir COLLAPSE
Do j=1, nchannels
  Do lev=1, nlevels
    od_layer(lev,j) = Max(od_layer(lev,j),-max_optical_depth)
    tau_layer(lev,j) = Exp(od_layer(lev,j))
    tau_ref(lev,j) = tau_layer(lev,j)
    transmission % tau_layers(lev,j) = tau_layer(lev,j)
  End Do
End Do

if(coef%id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  do j=1, nchannels
    chan=channels(j)
    if(coef%tt_val_chn(chan)==1)then
      do lev=1,nlevels
        if(tau_layer(lev,j)<coef%tt_a0(chan))then
          tau_layer(lev,j)=coef%tt_a1(chan)
          transmission % tau_layers(lev,j) = tau_layer(lev,j)
        endif
      enddo
    endif
  enddo
endif

!---------------------------------------------------------------------------------------
!2. Compute optical depth and transmittance at surface
!---------------------------------------------------------------------------------------
Do j = 1, nchannels
  prof       = lprofiles(j)
  levsurf    = aux(prof) % nearestlev_surf

  od_surf(j) = od_layer(levsurf,j)                                 + &
   & aux(prof) % pfraction_surf                                    * &
   & (od_layer(levsurf-1,j)                                        - &
   & od_layer(levsurf,j)) 

  if( aux(prof) % pfraction_surf >= 0._jprb ) then
    od_frac(j)= od_surf(j) - od_layer(levsurf-1,j)
  else
    od_frac(j)= od_surf(j) - od_layer(levsurf,j)
  end if

  tau_surf(j)     = Exp(od_surf(j))
  tau_ref_surf(j) = tau_surf(j)
Enddo

if(coef % id_sensor == sensor_id_hi .and. coef%fmv_model_ver >= 9)then
  Do j = 1, nchannels
    chan       = channels(j)
    if(coef%tt_val_chn(chan)==1)then
      if(tau_surf(j)<coef%tt_a0(chan))then
        tau_surf(j)=coef%tt_a1(chan)
      endif
    endif
  Enddo
endif


!---Loop over the streams-----------------------------------------------------------------

if(addaerosl.or.addclouds)then
  Do j = 1, nchannels
    prof       = lprofiles(j)
    levsurf    = aux(prof) % nearestlev_surf

    do ist=0,ircld%nstream(prof)
      od_surf_ac   =                                                               &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)                      + &
       & aux(prof) % pfraction_surf                                              * &
       & (transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)                   - &
       & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)) 


      if( aux(prof) % pfraction_surf >= 0._jprb ) then
        transmission%od_frac_ac(ist,j) = od_surf_ac - &
                                   & transmission_scatt_ir_stream%opdpac(ist,j,levsurf-1)
      else
        transmission%od_frac_ac(ist,j) = od_surf_ac - &
                                   & transmission_scatt_ir_stream%opdpac(ist,j,levsurf)
      end if

      transmission%tau_surf_ac(ist,j)     = Exp(-od_surf_ac)

      transmission%tau_ref_surf_ac(ist,j) =                                    &
       & transmission%tau_surf_ac(ist,j) 

      transmission%od_frac_t(ist,j)       =                                    &
       & -od_frac(j)+transmission%od_frac_ac(ist,j) 

      if(tau_surf(j)>=0)then
        transmission%tau_surf_t(ist,j)    =tau_surf(j)                       * &
         & transmission%tau_surf_ac(ist,j) 
      else
        transmission%tau_surf_t(ist,j)    =tau_surf(j)
      endif

      transmission%tau_ref_surf_t(ist,j)  =                                    &
       & transmission%tau_surf_t(ist,j) 
    enddo
  End Do
endif
!-----------------------------------------------------------------------------------------


!---------------------------------------------------------------------------------------
!3. Store transmittances for other streams and single stream for o/p
!---------------------------------------------------------------------------------------

if(addaerosl.or.addclouds)then
  Do j = 1, nchannels
    transmission % tau_total(j) = transmission%tau_surf_t(0,j)
  End Do
  Do j = 1, nchannels
    prof       = lprofiles(j)       ! Profile index
    do ist=0,ircld%nstream(prof)
      do i=1,nlevels
        if(tau_layer(i,j)>=0)then
          transmission % tau_layer(i,ist,j)=tau_layer(i,j)* &
           &  exp(-transmission_scatt_ir_stream%opdpac(ist,j,i)) 
        else
          transmission % tau_layer(i,ist,j)= tau_layer(i,j)
          transmission % od_layer(i,ist,j) = od_layer(i,j)
        endif
        transmission % od_singlelayer(i,ist,j) = od_singlelayer(i,j)+ &
         &  transmission_scatt_ir_stream%opdpacl(ist,j,i)
      enddo
    enddo
    do ist=0,ircld%nstream(prof)
      transmission % od_sfrac(ist,j) = transmission%od_frac_t(ist,j) 
      transmission % tau_surf(ist,j) = transmission%tau_surf_t(ist,j) 
    enddo
  End Do
  Do j = 1, nchannels
    do i=1,nlevels
      if(tau_layer(i,j)>=0)then
        transmission % tau_layers(i,j)=transmission % tau_layer(i,0,j)
      endif
    enddo
  End Do

else

  Do j = 1, nchannels
    transmission % tau_total(j) = tau_surf(j)
  End Do
  Do j = 1, nchannels
    prof       = lprofiles(j)       ! Profile index
    do ist=0,ircld%nstream(prof)
      do i=1,nlevels
        transmission % tau_layer(i,ist,j)      = tau_layer(i,j)
        transmission % od_singlelayer(i,ist,j) = od_singlelayer(i,j) 
        transmission % od_layer(i,ist,j) = od_layer(i,j)
      enddo
    enddo
    do ist=0,ircld%nstream(prof)
      transmission % od_sfrac(ist,j) = -od_frac(j)
      transmission % tau_surf(ist,j) = tau_surf(j)
    enddo
  End Do

endif

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_transmit
