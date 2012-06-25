!
Subroutine rttov_scatt_tl( &
     & errorstatus,        &! out
     & nlevels,            &! in
     & nchannels,          &! in
     & nprofiles,          &! in
     & channels,           &! in
     & frequencies,        &! in
     & lprofiles,          &! in
     & profiles,           &! in  
     & cld_profiles,       &! in
     & coef_rttov,         &! in
     & coef_scatt,         &! in
     & calcemiss,          &! in
     & emissivity_in,      &! in
     & profiles_tl,        &! inout
     & cld_profiles_tl,    &! in
     & emissivity_in_tl,   &! in
     & radiance,           &! inout
     & radiance_tl,        &! inout 
     & lnewcld,            &! in, optional
     & lusercfrac)          ! in, optional
     
  ! Description:
  ! TL of subroutine 
  ! to compute microwave multi-channel radiances and brightness
  ! temperatures for many profiles per call in a cloudy and/or rainy sky.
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
  ! - Bauer, P., 2002: Microwave radiative transfer modeling in clouds and 
  !     precipitation. Part I: Model description.
  !     NWP SAF Report No. NWPSAF-EC-TR-005, 21 pp.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative 
  !     transfer modeling in clouds and precipitation. Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans:comparison with SSM/I observations. 
  !     Mon. Wea. Rev., 131, 1240-1255.
  ! - Smith, E. A., P. Bauer, F. S. Marzano, C. D. Kummerow, D. McKague, 
  !     A. Mugnai, G. Panegrossi, 2002:
  !     Intercomparison of microwave radiative transfer models for precipitating clouds.
  !     IEEE Trans. Geosci. Remote Sens. 40, 541-549.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !   1.0    09/2002      Initial version     (F. Chevallier)
  !   1.1    05/2003      RTTOV7.3 compatible (F. Chevallier)
  !   1.2    03/2004      Added polarimetry   (R. Saunders)
  !   1.3    08/2004      Polarimetry fixes   (U. O'Keeffe)
  !   1.4    11/2004      Clean-up            (P. Bauer)
  !   1.5    07/2005      Polarimetry fixes   (U. O'Keeffe)
  !   1.6    11/2005      Add errorstatus to iniscatt arguments and use a temporary
  !                       radiance type for the calcpolarisation call (J Cameron)
  !   1.7    11/2007      RTTOV9 version      (A. Geer)
  !   1.8    07/2008      Clear sky speed-ups (A. Geer)
  !   1.9    10/2008      Revised cloud partitioning (A. Geer)
  !   1.10   11/2009      User may supply the average cloud fraction (A. Geer)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !   Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  
  USE YOMHOOK, ONLY: LHOOK , DR_HOOK
  
  Use rttov_const, Only :   &
       & errorstatus_success ,&
       & errorstatus_fatal, &
       & sensor_id_mw     , &
       & ccthres

  Use rttov_types, Only :    &
       & rttov_coef           ,&
       & rttov_scatt_coef     ,&
       & rttov_coef_scatt_ir  ,&
       & rttov_optpar_ir      ,&
       & geometry_Type        ,&
       & profile_Type         ,&
       & profile_cloud_Type   ,&
       & profile_scatt_aux    ,&
       & transmission_Type    ,&
       & radiance_Type        

  Use parkind1, Only : jpim     ,jprb

  Implicit None


!* Subroutine arguments:
  Integer (Kind=jpim), Intent (in)  :: nlevels ! Number of levels
  Integer (Kind=jpim), Intent (in)  :: nprofiles  ! Number of profiles
  Integer (Kind=jpim), Intent (in)  :: nchannels  ! Number of channels*profiles=radiances
  Integer (Kind=jpim), Intent (in)  :: channels    (nchannels) ! Channel indices
  Integer (Kind=jpim), Intent (in)  :: frequencies (nchannels) ! Frequency indices
  Integer (Kind=jpim), Intent (in)  :: lprofiles   (nchannels) ! Profile indices
  Integer (Kind=jpim), Intent (out) :: errorstatus (nprofiles) ! Error return flag

  Logical,             Intent (in)  :: calcemiss        (nchannels)         ! Switch for emmissivity calculation
  Real    (Kind=jprb), Intent (in)  :: emissivity_in    (nchannels)         ! Surface emmissivity 
  Real    (Kind=jprb), Intent (in)  :: emissivity_in_tl (nchannels)         ! Surface emmissivity 
  
  Type (profile_Type),        Intent (in)    :: profiles        (nprofiles) ! Atmospheric profiles
  Type (profile_Type),        Intent (inout) :: profiles_tl     (nprofiles)    
  Type (rttov_coef),          Intent (in)    :: coef_rttov                  ! RTTOV Coefficients
  Type (rttov_scatt_coef),    Intent (in)    :: coef_scatt                  ! RTTOV_SCATT Coefficients
  Type (profile_cloud_Type),  Intent (in)    :: cld_profiles    (nprofiles) ! Cloud profiles 
  Type (profile_cloud_Type),  Intent (in)    :: cld_profiles_tl (nprofiles)   
  Type (radiance_Type),       Intent (inout) :: radiance                    ! Radiances
  Type (radiance_Type),       Intent (inout) :: radiance_tl          

  Logical, optional, Intent(in)   :: lnewcld ! Switch on revised cloud/rain treatment
  Logical, optional, Intent(in)   :: lusercfrac ! Take cloud fraction from supplied cfrac

!INTF

#include "rttov_tl.h"
#include "rttov_iniscatt_tl.h"
#include "rttov_eddington_tl.h"
#include "rttov_errorreport.h"
 
  Integer (Kind=jpim), target :: sa__mclayer    (nchannels)
  Integer (Kind=jpim), target :: sa_tl__mclayer (nchannels)
   
  Real (Kind=jprb), target :: t__tau_total     (nchannels)
  Real (Kind=jprb), target :: t__tau_layers    (nlevels,nchannels)
  Real (Kind=jprb), target :: t_tl__tau_total  (nchannels)
  Real (Kind=jprb), target :: t_tl__tau_layers (nlevels,nchannels)
  
  Real (Kind=jprb), target :: sa__cfrac   (nprofiles)  
  Real (Kind=jprb), target :: sa__ems_bnd (nchannels)
  Real (Kind=jprb), target :: sa__ref_bnd (nchannels)
  Real (Kind=jprb), target :: sa__ems_cld (nchannels)
  Real (Kind=jprb), target :: sa__ref_cld (nchannels)
  
  Real (Kind=jprb), target :: sa__tbd (nprofiles,nlevels+1)
  
  Real (Kind=jprb), target :: sa__delta  (nchannels,nlevels)
  Real (Kind=jprb), target :: sa__tau    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa__ext    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa__ssa    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa__asm    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa__lambda (nchannels,nlevels)
  Real (Kind=jprb), target :: sa__h      (nchannels,nlevels)
  
  Real (Kind=jprb), target :: sa__b0     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__b1     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__bn     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__dz     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__clw    (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__ciw    (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__totalice (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__rain   (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa__sp     (nprofiles,nlevels)

  Real (Kind=jprb), target :: sa_tl__cfrac   (nprofiles)
  Real (Kind=jprb), target :: sa_tl__ems_bnd (nchannels)
  Real (Kind=jprb), target :: sa_tl__ref_bnd (nchannels)
  Real (Kind=jprb), target :: sa_tl__ems_cld (nchannels)
  Real (Kind=jprb), target :: sa_tl__ref_cld (nchannels)
  
  Real (Kind=jprb), target :: sa_tl__tbd (nprofiles,nlevels+1)
  
  Real (Kind=jprb), target :: sa_tl__delta  (nchannels,nlevels)
  Real (Kind=jprb), target :: sa_tl__tau    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa_tl__ext    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa_tl__ssa    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa_tl__asm    (nchannels,nlevels)
  Real (Kind=jprb), target :: sa_tl__lambda (nchannels,nlevels)
  Real (Kind=jprb), target :: sa_tl__h      (nchannels,nlevels)
  
  Real (Kind=jprb), target :: sa_tl__b0     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__b1     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__bn     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__dz     (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__clw    (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__ciw    (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__totalice (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__rain   (nprofiles,nlevels)
  Real (Kind=jprb), target :: sa_tl__sp     (nprofiles,nlevels)

!* Local variables:
  Logical             :: addinterp, addcloud, addsun, addaerosol, switchrad
  Logical             :: usenewcld, usercfrac
  Integer (Kind=jpim) :: iprof, ichan     
  Real    (Kind=jprb) :: cfrac_local   (nprofiles)
  Real    (Kind=jprb) :: cfrac_local_tl(nprofiles)
  Real    (Kind=jprb) :: emissivity    (nchannels)            
  Real    (Kind=jprb) :: emissivity_tl (nchannels)  
  Real    (Kind=jprb) :: cld_bt        (nchannels)            
  Real    (Kind=jprb) :: cld_bt_tl     (nchannels)  
    
  Type (transmission_Type) :: transmission, transmission_tl
  Type (geometry_Type)     :: angles (nprofiles)
  Type (profile_scatt_aux) :: scatt_aux, scatt_aux_tl
  Type (rttov_optpar_ir)   :: optp   
  Type (rttov_coef_scatt_ir) :: coef_scatt_ir                             

  Character (len=80) :: errMessage
  Character (len=15) :: NameOfRoutine = 'rttov_scatt_tl '
  
  Real (KIND=JPRB) :: ZHOOK_HANDLE        

  !- End of header --------------------------------------------------------
  
  if (lhook) call dr_hook('RTTOV_SCATT_TL',0,zhook_handle)

  usenewcld = .false.
  if(present(lnewcld)) then
    if(lnewcld) usenewcld = .true.
  endif

  usercfrac      = .false.
  if(present(lusercfrac)) then
    if(lusercfrac) usercfrac = .true.
  endif
  
  errorstatus (:) = errorstatus_success

  ! We do not make use of IR aerosols or scattering and in that case, the 
  ! following coefficients are not used by RTTOV_DIRECT, except for initialising
  ! an unused target variable. Ideally I would make optp and coef_scatt_ir
  ! optional.
  coef_scatt_ir % fmv_aer_comp = 1
  coef_scatt_ir % fmv_wcl_comp = 1

  transmission % tau_total  => t__tau_total
  transmission % tau_layers => t__tau_layers

  transmission_tl % tau_total  => t_tl__tau_total
  transmission_tl % tau_layers => t_tl__tau_layers

  scatt_aux % cfrac    => sa__cfrac
  scatt_aux % ems_bnd  => sa__ems_bnd
  scatt_aux % ref_bnd  => sa__ref_bnd
  scatt_aux % ems_cld  => sa__ems_cld
  scatt_aux % ref_cld  => sa__ref_cld
  scatt_aux % tbd      => sa__tbd
  scatt_aux % mclayer  => sa__mclayer
  scatt_aux % delta    => sa__delta
  scatt_aux % tau      => sa__tau
  scatt_aux % ext      => sa__ext
  scatt_aux % ssa      => sa__ssa
  scatt_aux % asm      => sa__asm
  scatt_aux % lambda   => sa__lambda
  scatt_aux % h        => sa__h
  scatt_aux % b0       => sa__b0
  scatt_aux % b1       => sa__b1
  scatt_aux % bn       => sa__bn
  scatt_aux % dz       => sa__dz
  scatt_aux % clw      => sa__clw
  scatt_aux % ciw      => sa__ciw
  scatt_aux % totalice => sa__totalice
  scatt_aux % rain     => sa__rain
  scatt_aux % sp       => sa__sp

  scatt_aux_tl % cfrac    => sa_tl__cfrac
  scatt_aux_tl % ems_bnd  => sa_tl__ems_bnd
  scatt_aux_tl % ref_bnd  => sa_tl__ref_bnd
  scatt_aux_tl % ems_cld  => sa_tl__ems_cld
  scatt_aux_tl % ref_cld  => sa_tl__ref_cld
  scatt_aux_tl % tbd      => sa_tl__tbd
  scatt_aux_tl % mclayer  => sa_tl__mclayer
  scatt_aux_tl % delta    => sa_tl__delta
  scatt_aux_tl % tau      => sa_tl__tau
  scatt_aux_tl % ext      => sa_tl__ext
  scatt_aux_tl % ssa      => sa_tl__ssa
  scatt_aux_tl % asm      => sa_tl__asm
  scatt_aux_tl % lambda   => sa_tl__lambda
  scatt_aux_tl % h        => sa_tl__h
  scatt_aux_tl % b0       => sa_tl__b0
  scatt_aux_tl % b1       => sa_tl__b1
  scatt_aux_tl % bn       => sa_tl__bn
  scatt_aux_tl % dz       => sa_tl__dz
  scatt_aux_tl % clw      => sa_tl__clw
  scatt_aux_tl % ciw      => sa_tl__ciw
  scatt_aux_tl % totalice => sa_tl__totalice
  scatt_aux_tl % rain     => sa_tl__rain
  scatt_aux_tl % sp       => sa_tl__sp

  ! Check inputs
  ! ------------
  Do iprof = 1, nprofiles
    If ( profiles(iprof) % s2m % p /= cld_profiles(iprof) % ph(nlevels+1) ) Then
      errorstatus(:) = errorstatus_fatal
      Write( errMessage, '( "Surface pressure and lowest half level should be identical")' )
      Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT',1_jpim,ZHOOK_HANDLE)
      Return
    End If
  End Do

!*         1.   Gas absorption
  switchrad = .true.   ! input to RTTOV is BT  

  ! Profiles will be interpolated from model/RTTOV-SCATT levels to 
  ! RTTOV coefficient levels within RTTOV itself.
  addinterp  = .true.  
  addcloud   = .false.
  addsun     = .false.
  addaerosol = .false. 
  
  emissivity    (:) = emissivity_in    (:)
  emissivity_tl (:) = emissivity_in_tl (:)

  Call rttov_tl(             &
     & errorstatus,          &! out
     & nprofiles,            &! in
     & nchannels,            &! in
     & channels,             &! in
     & lprofiles,            &! in
     & addinterp,            &! in
     & profiles,             &! in
     & profiles_tl,          &! in
     & coef_rttov,           &! in
     & coef_scatt_ir,        &! in (not used here)
     & optp,                 &! in (not used here)
     & addsun,               &! in
     & addaerosol,           &! in
     & addcloud,             &! in
     & calcemiss,            &! in
     & emissivity,           &! inout
     & emissivity_tl,        &! inout
     & transmission,         &! inout
     & transmission_tl,      &! inout
     & radiance,             &! inout
     & radiance_tl     )      ! inout
     
  If ( any( errorstatus(:) == errorstatus_fatal ) ) Then
     Write( errMessage, '( "error in rttov_tl")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_TL',1_jpim,ZHOOK_HANDLE)
     Return
  End If
 
  scatt_aux_tl % ems_cld (:) = emissivity_in_tl (:)
  scatt_aux    % ems_cld (:) = emissivity_in    (:)      
  scatt_aux_tl % ref_cld (:) = -1.0_JPRB * emissivity_in_tl (:)
  scatt_aux    % ref_cld (:) =  1.0_JPRB - emissivity_in    (:)      
  
!*  2.   Initialisations for Eddington
  Call rttov_iniscatt_tl(    &
        & errorstatus,       &! out
        & nlevels,           &! in
        & nchannels,         &! in
        & nprofiles,         &! in
        & channels,          &! in
        & frequencies,       &! in
        & lprofiles,         &! in
        & profiles,          &! in 
        & profiles_tl,       &! in 
        & cld_profiles,      &! in
        & cld_profiles_tl,   &! in
        & coef_rttov,        &! in  
        & coef_scatt,        &! in  
        & transmission,      &! in
        & transmission_tl,   &! in
        & calcemiss,         &! in
        & usenewcld,         &! in
        & usercfrac,         &! in
        & angles,            &! out
        & scatt_aux,         &! inout
        & scatt_aux_tl)       ! inout   

  If ( any( errorstatus(:) == errorstatus_fatal ) ) Then
     Write( errMessage, '( "error in rttov_iniscatt_tl")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_TL',1_jpim,ZHOOK_HANDLE)
     Return
  End If

!* 3.   Eddington (in temperature space)
  Call rttov_eddington_tl(   &
        & nlevels,        &! in
        & nchannels,         &! in
        & nprofiles,         &! in
        & lprofiles,         &! in
        & angles,            &! in
        & profiles,          &! in  
        & profiles_tl,       &! in  
        & scatt_aux,         &! in
        & scatt_aux_tl,      &! in
        & cld_bt,            &! out  
        & cld_bt_tl)          ! out   

!*  4.   Combine clear and cloudy parts

  Do ichan = 1, nchannels
    iprof = lprofiles (ichan)
    if (scatt_aux % cfrac (iprof) > ccthres ) then
             
      radiance_tl % bt (ichan) = &
       &   scatt_aux % cfrac (iprof)                      * cld_bt_tl (ichan)  & 
       & + (cld_bt (ichan) - radiance % bt_clear (ichan)) * scatt_aux_tl % cfrac (iprof) &
       & + (1.0_JPRB - scatt_aux % cfrac (iprof))         * radiance_tl % bt_clear (ichan) 

      radiance % bt (ichan) = cld_bt (ichan) * scatt_aux % cfrac (iprof)   & 
       & + radiance % bt_clear (ichan) * (1.0_JPRB - scatt_aux % cfrac (iprof)) 

    else

      radiance_tl % bt (ichan) = radiance_tl % bt_clear (ichan) 
      radiance    % bt (ichan) = radiance    % bt_clear (ichan) 

    endif
  End Do
   
  if (lhook) call dr_hook('RTTOV_SCATT_TL',1,zhook_handle) 
  
End Subroutine rttov_scatt_tl
