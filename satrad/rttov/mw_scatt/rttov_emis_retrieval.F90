!
Subroutine rttov_emis_retrieval( &
        & chanprof,          &! in
        & lpolarimetric,     &! in
        & coef_rttov,        &! in
        & profiles,          &! in
        & scatt_aux,         &! in
        & emissivity,        &! in
        & transmission,      &! in
        & radiance,          &! in
        & sfc_terms,         &! in
        & obs_tb,            &! in
        & land_emis)          ! out

  ! Description:
  !
  ! To compute retrieved emissivities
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
  !    Copyright 2013, EUMETSAT, All Rights Reserved.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !   1.0    03/2013   Initial version     Fabrizio Baordo
  !   2.0    06/2013   RTTOV-11            Alan Geer
  
  Use rttov_types, only : rttov_coefs, rttov_profile, rttov_radiance2, rttov_chanprof, &
          & rttov_emissivity 
  Use parkind1, only : jpim, jprb, jplm
  Use rttov_types, only : rttov_profile_scatt_aux,rttov_transmission, eddington_sfc_type   

!INTF_OFF
  Use rttov_const, Only : tcosmic, ccthres  

  USE YOMHOOK, ONLY: LHOOK , DR_HOOK
!INTF_ON
  Implicit None

  !* Subroutine arguments:
  Type(rttov_chanprof),     Intent (in)  :: chanprof(:) ! Channel and profile indices
  Logical (Kind=jplm),      Intent (in)  :: lpolarimetric(size(chanprof))
  Type (rttov_coefs),       Intent (in)  :: coef_rttov               ! RTTOV Coefficients
  Type (rttov_profile),      Intent (in)  :: profiles(:)  
  Type (rttov_profile_scatt_aux), Intent (in)  :: scatt_aux  
  Type (rttov_emissivity),  Intent (in)  :: emissivity (size(chanprof))
  Type (rttov_transmission), Intent (in)  :: transmission  
  Type (rttov_radiance2),    Intent (in)  :: radiance                 ! Radiances
  Type (eddington_sfc_type),Intent (in)  :: sfc_terms ! Downward radiance source terms, Upward radiance source terms, Total transmittancs
  Real (Kind=jprb),         Intent (in)  :: obs_tb (size(chanprof))   ! Observed TB 
  Real (Kind=jprb),         Intent (out) :: land_emis (size(chanprof))

!INTF_END

#include "rttov_calcrad_basic.intfb.h"
 
  !* Local variables:
  Integer (Kind=jpim) :: nchannels

  Integer (Kind=jpim) :: iprof, ichan, i_chan         
  
  !* Variables for emissivity calculations
  Real    (Kind=jprb) :: radobs (size(chanprof))   

  Real(Kind=jprb)     :: tau_clr(size(chanprof))   
  Real(Kind=jprb)     :: radup_clr(size(chanprof)) 
  Real(Kind=jprb)     :: raddown_clr(size(chanprof))    

  Real(Kind=jprb)     :: tau_cld(size(chanprof))   
  Real(Kind=jprb)     :: tup_cld(size(chanprof))   
  Real(Kind=jprb)     :: tdown_cld(size(chanprof))   
  Real(Kind=jprb)     :: radup_cld(size(chanprof))   
  Real(Kind=jprb)     :: raddown_cld(size(chanprof))   

  Real(Kind=jprb)     :: tbcosmic(size(chanprof)) 
  Real(Kind=jprb)     :: radcosmic(size(chanprof)) 

  Real(Kind=jprb)     :: tskin, rtskin
  Real    (Kind=jprb) :: tskinVect (size(chanprof))   
  Real    (Kind=jprb) :: radtskin (size(chanprof))   

  Real(Kind=jprb)     :: tot_t_up, tot_t_down, tot_tau, c, ee, denom
                    
  Character (len=21) :: NameOfRoutine = 'rttov_emis_retrieval '
  
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
  !- End of header --------------------------------------------------------

  if (lhook) call dr_hook('RTTOV_EMIS_RETRIEVAL',0_jpim,zhook_handle)

  nchannels = size(chanprof)

  !* Prepare variables for emissivity retrieval

  !* cosmic radiation (temperature space)
  tbcosmic = tcosmic

  !* Clear variable from rttov_direct
  tau_clr     = transmission % tau_total
  radup_clr   = radiance % upclear
  raddown_clr = radiance % dnclear

  !* Cloudy variable from rttov_eddington
  tau_cld   = sfc_terms % tau
  tup_cld   = sfc_terms % t_up
  tdown_cld = sfc_terms % t_down

  !* From Temperature to Radiance Space
  !* downwelling radiation
  Call rttov_calcrad_basic( &
    & chanprof,            & ! in
    & coef_rttov % coef,   & ! in
    & tup_cld,             & ! in
    & radup_cld)             ! out

  !* upwelling radiation
  Call rttov_calcrad_basic( &
    & chanprof,            & ! in
    & coef_rttov % coef,   & ! in
    & tdown_cld,           & ! in
    & raddown_cld)           ! out

  !* Cosmic radiation
  Call rttov_calcrad_basic( &
    & chanprof,            & ! in
    & coef_rttov % coef,   & ! in
    & tbcosmic,            & ! in
    & radcosmic)             ! out

  !* observed TB
  Call rttov_calcrad_basic( &
    & chanprof,            & ! in
    & coef_rttov % coef,   & ! in
    & obs_tb,              & ! in
    & radobs)                ! out

  Do ichan = 1, nchannels
    iprof = chanprof(ichan)%prof 

    tskin = profiles(iprof) % skin % t 
    tskinVect(ichan) = tskin

  End Do

  !* Tskin
  Call rttov_calcrad_basic( &
        & chanprof,            & ! in
        & coef_rttov % coef,   & ! in
        & tskinVect,           & ! in
        & radtskin)             ! out

  Do ichan = 1, nchannels

    iprof = chanprof(ichan)%prof 

    if (scatt_aux % cfrac (iprof) > ccthres .and. .not. lpolarimetric(ichan)) then 

      ! All-sky

      ee = scatt_aux % ems_cld (ichan)

      c = scatt_aux % cfrac (iprof)
      rtskin = radtskin(ichan)     

      !* Clear Upward & downward radiation
      radup_clr(ichan)   = radup_clr(ichan) - ee*tau_clr(ichan)*rtskin
      raddown_clr(ichan) = ( raddown_clr(ichan) + radcosmic(ichan)*tau_clr(ichan) )*tau_clr(ichan)

      !* Cloudy Upward & downward radiation
      radup_cld(ichan)   = radup_cld(ichan) - ee*tau_cld(ichan)*rtskin                   
      raddown_cld(ichan) = raddown_cld(ichan)*tau_cld(ichan) !cosmic contribution already considered within rttov_eddington

      !* Combine Clear + Cloudy
      tot_t_up   = c*radup_cld(ichan)   + (1.0_JPRB - c)*radup_clr(ichan)
      tot_t_down = c*raddown_cld(ichan) + (1.0_JPRB - c)*raddown_clr(ichan)
      tot_tau    = c*tau_cld(ichan)     + (1.0_JPRB - c)*tau_clr(ichan)

      denom = (tot_tau*rtskin - tot_t_down)
      if( abs(denom) > 1E-20_JPRB) then
        land_emis(ichan) = (radobs(ichan) - tot_t_up - tot_t_down) / denom
      else
        ! Protect against divison by zero, and return an obviously bad emissivity value
        land_emis(ichan) = -1.0_JPRB
      endif
    else

      ! Clear-sky

      ee = emissivity(ichan) % emis_out
      rtskin = radtskin(ichan) 
      
      !* Clear Upward & downward radiation
      radup_clr(ichan)   = radup_clr(ichan) - ee*tau_clr(ichan)*rtskin
      raddown_clr(ichan) = ( raddown_clr(ichan) + radcosmic(ichan)*tau_clr(ichan) )*tau_clr(ichan)

      denom = ( tau_clr(ichan)*rtskin - raddown_clr(ichan) )
      if( abs(denom) > 1E-20_JPRB) then
        land_emis(ichan) = ( radobs(ichan) - radup_clr(ichan) - raddown_clr(ichan) ) / denom
      else
        ! Protect against divison by zero, and return an obviously bad emissivity value
        land_emis(ichan) = -1.0_JPRB
      endif

    endif

  End Do

  if (lhook) call dr_hook('RTTOV_EMIS_RETRIEVAL',1_jpim,zhook_handle)

End Subroutine rttov_emis_retrieval
