
!
Subroutine rttov_scatt_ad( &
     & errorstatus,  &! out
     & nfrequencies, &! in
     & nchannels,    &! in
     & nbtout,       &! in
     & nprofiles,    &! in
     & channels,     &! in
     & polarisations, &! in
     & lprofiles,    &! in
     & profiles,     &! inout  (to invalid clw absorption)
     & cld_profiles, &! in
     & coef_rttov,   &! in
     & coef_scatt,   &! in
     & calcemiss,    &! in
     & emissivity,   &! inout
     & profiles_ad,     &! inout
     & cld_profiles_ad, &! inout
     & emissivity_ad,   &! inout
     & cld_radiance,    &! inout
     & cld_radiance_ad ) ! inout 
  ! Description:
  ! AD of subroutine 
  ! to compute microwave multi-channel radiances and brightness
  ! temperatures for many profiles per call in a cloudy and/or rainy sky.
  !
  ! According to the argument switchrad the main input total or bt is used
  ! switchrad == true    bt is the input, brightness temperature
  ! switchrad == false   total is the input, radiance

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
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans: comparison with SSM/I observations. 
  !     Mon. Wea. Rev., 131, 1240-1255.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       09/2002   Initial version (F. Chevallier)
  !  1.1       05/2003   New F90 code with structures (F. Chevallier)
  !                      Add new variables in scatt_aux type (E. Moreau)
  !  1.2       15/1/04   Added Polarimetry interface to rttov calls (R Saunders)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :   &
       & errorstatus_success ,&
       & errorstatus_fatal  
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       & rttov_coef           ,&
       & rttov_scatt_coef     ,&
       & geometry_Type        ,&
       & profile_Type         ,&
       & profile_cloud_Type   ,&
       & profile_scatt_aux    ,&
       & transmission_Type    ,&
       & radiance_Type        ,&
       & radiance_cloud_Type 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

#include "rttov_direct.h"
#include "rttov_ad.h"

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)    :: nbtout  ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nfrequencies  ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nchannels  ! Number of output radiances
                                                       !  (= channels used * profiles) 
  Integer(Kind=jpim),    Intent(in)    :: nprofiles  ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: channels(nfrequencies)      ! Channel indices
  Integer(Kind=jpim),    Intent(in)    :: polarisations(nchannels,3)      ! Channel indices
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nfrequencies)     ! Profiles indices
  Type(profile_Type),       Intent(inout) :: profiles(nprofiles)    ! Profiles on RTTOV levels
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles)! Cloud profiles on NWP levels
  Type(rttov_coef),         Intent(in)    :: coef_rttov             ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt             ! RTTOV_SCATT Coefficients
  Logical,                  Intent(in)    :: calcemiss(nchannels)   ! switch for emmissivity calc.
  Real(Kind=jprb),                     Intent(inout) :: emissivity(nchannels)  ! surface emmissivity 
  Real(Kind=jprb),                     Intent(inout) :: emissivity_ad(nchannels)  ! surface emmissivity 
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance           ! radiances (mw/cm-1/ster/sq.m)
  Integer(Kind=jpim),                  Intent(out)   :: errorstatus(nprofiles)  ! return flag

  Type(profile_Type),       Intent(inout) :: profiles_ad(nprofiles)    ! Profiles on RTTOV levels
  Type(profile_cloud_Type), Intent(inout) :: cld_profiles_ad(nprofiles)! Cloud profiles on NWP levels
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance_ad           ! radiances (mw/cm-1/ster/sq.m)

  !local variables:
  Logical :: addcloud
  Logical :: switchrad
  Integer(Kind=jpim) :: ipf    ! loop indice
  Integer(Kind=jpim) :: chan,i      ! loop indices
  Integer(Kind=jpim) :: alloc_status(29)
  Real(Kind=jprb)    :: t_effective       ! effective temperature
  Real(Kind=jprb)    :: t_effective_ad    ! effective temperature
  Type(geometry_Type)     :: angles(nprofiles)
  Type(profile_scatt_aux) :: scatt_aux
  Type(profile_scatt_aux) :: scatt_aux_ad
  Type(transmission_Type) :: transmission    
  Type(transmission_Type) :: transmission_ad
  Real(Kind=jprb)                    :: zcld_radiance_bt(nchannels)
  Real(Kind=jprb)                    :: total_ref(nchannels), bt_ref(nchannels)

  Character (len=80) :: errMessage
  Character (len=15) :: NameOfRoutine = 'rttov_scatt_ad '

  Type(radiance_Type) :: radiance
  Type(radiance_Type) :: radiance_ad
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
  !- End of header --------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',0,ZHOOK_HANDLE)
  errorstatus(:)  = errorstatus_success
  alloc_status(:) = 0

  ! allocate arrays 
  radiance % clear     => cld_radiance % clear
  radiance % clear_out => cld_radiance % clear_out
  radiance % cloudy    => cld_radiance % cloudy
  radiance % total     => cld_radiance % total
  radiance % total_out => cld_radiance % total_out
  radiance % bt        => cld_radiance % bt
  radiance % bt_clear  => cld_radiance % bt_clear
  radiance % out       => cld_radiance % out
  radiance % out_clear => cld_radiance % out_clear
  radiance % upclear   => cld_radiance % upclear
  radiance % dnclear   => cld_radiance % dnclear
  radiance % reflclear => cld_radiance % reflclear
  Allocate( radiance % overcast(coef_rttov % nlevels, nchannels) ,stat=alloc_status(1))
  Allocate( radiance % downcld(coef_rttov % nlevels, nchannels) ,stat=alloc_status(2))
  Allocate( scatt_aux % ccmax(nprofiles)   ,stat=alloc_status(3))
  Allocate( scatt_aux % ems_bnd(nchannels) ,stat=alloc_status(4))
  Allocate( scatt_aux % ref_bnd(nchannels) ,stat=alloc_status(5))
  Allocate( scatt_aux % ems_cld(nchannels) ,stat=alloc_status(6))
  Allocate( scatt_aux % ref_cld(nchannels) ,stat=alloc_status(7))
  Allocate( transmission % tau_surf      ( nchannels ) ,stat=alloc_status(8))
  Allocate( transmission % tau_layer     ( coef_rttov % nlevels, nchannels ) ,stat=alloc_status(9))
  Allocate( transmission % od_singlelayer( coef_rttov % nlevels, nchannels ) ,stat=alloc_status(10))
  Allocate( scatt_aux % tbd(nprofiles, cld_profiles(1) % nlevels + 1)                  ,stat=alloc_status(12))
  Allocate( scatt_aux % mclayer(nchannels)                            ,stat=alloc_status(14))
  Allocate( scatt_aux % delta  (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(15))  
  Allocate( scatt_aux % tau    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(16)) 
  Allocate( scatt_aux % ext    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(17))   
  Allocate( scatt_aux % ssa    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(18))  
  Allocate( scatt_aux % asm    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(19))   
  Allocate( scatt_aux % lambda (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(20))  
  Allocate( scatt_aux % h      (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(21)) 
  Allocate( scatt_aux % b0     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(22)) 
  Allocate( scatt_aux % b1     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(23)) 
  Allocate( scatt_aux % bn     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(24)) 
  Allocate( scatt_aux % dz     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(25))
  Allocate( scatt_aux % clw    (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(26)) 
  Allocate( scatt_aux % ciw    (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(27)) 
  Allocate( scatt_aux % rain   (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(28)) 
  Allocate( scatt_aux % sp     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(29))  
         
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "mem allocation error")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',1,ZHOOK_HANDLE)
     Return
  End If

  radiance_ad % clear     => cld_radiance_ad % clear
  radiance_ad % clear_out => cld_radiance_ad % clear_out
  radiance_ad % cloudy    => cld_radiance_ad % cloudy
  radiance_ad % total     => cld_radiance_ad % total
  radiance_ad % total_out => cld_radiance_ad % total_out
  radiance_ad % bt        => cld_radiance_ad % bt
  radiance_ad % bt_clear  => cld_radiance_ad % bt_clear
  radiance_ad % out       => cld_radiance_ad % out
  radiance_ad % out_clear => cld_radiance_ad % out_clear
  radiance_ad % dnclear   => cld_radiance_ad % dnclear
  radiance_ad % upclear   => cld_radiance_ad % upclear
  radiance_ad % reflclear => cld_radiance_ad % reflclear
  Allocate( radiance_ad % overcast(coef_rttov % nlevels, nchannels) ,stat=alloc_status(1))
  Allocate( scatt_aux_ad % ccmax(nprofiles)   ,stat=alloc_status(3))
  Allocate( scatt_aux_ad % ems_bnd(nchannels) ,stat=alloc_status(4))
  Allocate( scatt_aux_ad % ref_bnd(nchannels) ,stat=alloc_status(5))
  Allocate( scatt_aux_ad % ems_cld(nchannels) ,stat=alloc_status(6))
  Allocate( scatt_aux_ad % ref_cld(nchannels) ,stat=alloc_status(7))
  Allocate( transmission_ad % tau_surf      ( nchannels ) ,stat=alloc_status(8))
  Allocate( transmission_ad % tau_layer     ( coef_rttov % nlevels, nchannels ) ,stat=alloc_status(9))
  Allocate( transmission_ad % od_singlelayer( coef_rttov % nlevels, nchannels ) ,stat=alloc_status(10))
  Allocate( scatt_aux_ad % tbd(nprofiles, cld_profiles(1) % nlevels + 1)                  ,stat=alloc_status(12))
  Allocate( scatt_aux_ad % delta  (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(15))  
  Allocate( scatt_aux_ad % tau    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(16)) 
  Allocate( scatt_aux_ad % ext    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(17))   
  Allocate( scatt_aux_ad % ssa    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(18))  
  Allocate( scatt_aux_ad % asm    (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(19))   
  Allocate( scatt_aux_ad % lambda (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(20))  
  Allocate( scatt_aux_ad % h      (nchannels, cld_profiles(1) % nlevels) ,stat=alloc_status(21)) 
  Allocate( scatt_aux_ad % b0     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(22)) 
  Allocate( scatt_aux_ad % b1     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(23)) 
  Allocate( scatt_aux_ad % bn     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(24)) 
  Allocate( scatt_aux_ad % dz     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(25))
  Allocate( scatt_aux_ad % clw    (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(26)) 
  Allocate( scatt_aux_ad % ciw    (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(27)) 
  Allocate( scatt_aux_ad % rain   (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(28)) 
  Allocate( scatt_aux_ad % sp     (nprofiles, cld_profiles(1) % nlevels) ,stat=alloc_status(29))  
         
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "mem allocation error")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',1,ZHOOK_HANDLE)
     Return
  End If

  !*         1.   Gas absorption

  addcloud = .False.
  ! No calculation of CLW absorption inside "classical" RTTOV
  If ( Any(.Not.profiles(:)%clw_Data) ) Then
     ! warning message
     profiles(:)%clw_Data = .False.
  End If

  Call rttov_direct( &
        & errorstatus,  &! out
        & nfrequencies, &! in
        & nchannels,    &! in
        & nbtout,       &! in
        & nprofiles,    &! in
        & channels,     &! in
        & polarisations, &! in
        & lprofiles,    &! in
        & profiles,     &! in
        & coef_rttov,   &! in
        & addcloud,     &! in
        & calcemiss,    &! in
        & emissivity,   &! inout
        & transmission, &! inout
        & radiance     ) ! inout 

  If ( any( errorstatus(:) == errorstatus_fatal ) ) Then
     Write( errMessage, '( "error in rttov_direct")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',1,ZHOOK_HANDLE)
     Return
  End If

  !*  2.   Initialisations for Eddington
  Call rttov_iniscatt( &
        & nfrequencies,      &! in
        & nprofiles,         &! in
        & nchannels,         &! in
        & channels,          &! in
        & polarisations,     &! in
        & lprofiles,         &! in
        & profiles,          &! in  
        & cld_profiles,      &! in
        & coef_rttov,        &! in  (frequencies mw)
        & coef_scatt,        &! in  
        & transmission,      &! in
        & angles,            &! out
        & scatt_aux,         &! inout
        & cld_radiance)       ! inout   


  !* 3.   Eddington (in temperature space)
  Call rttov_eddington(  &
        & nfrequencies, &! in
        & nchannels,         &! in
        & nprofiles,         &! in
        & lprofiles,         &! in
        & angles,            &! in
        & profiles,          &! in  
        & cld_profiles,      &! in  
        & coef_scatt,        &! in  
        & scatt_aux,         &! in
        & cld_radiance)       ! inout   

  !*  4.   Combine clear and cloudy parts
  Do i = 1, nchannels
     ipf = lprofiles (i)
     zcld_radiance_bt(i)   = cld_radiance % bt       (i)
     cld_radiance % bt (i) = cld_radiance % bt       (i) * scatt_aux       % ccmax(ipf) +&
                            & radiance     % bt_clear (i) * (1._JPRB - scatt_aux % ccmax(ipf)) 
  End Do
!  radiance%out = radiance%bt
!  radiance%out_clear = radiance%bt_clear


  !-----------------------------------------------------------
  ! AD code
  !-----------------------------------------------------------

  scatt_aux_ad % ccmax(:)   = 0._JPRB
  scatt_aux_ad % ems_bnd(:) = 0._JPRB
  scatt_aux_ad % ref_bnd(:) = 0._JPRB
  scatt_aux_ad % ems_cld(:) = 0._JPRB
  scatt_aux_ad % ref_cld(:) = 0._JPRB
  scatt_aux_ad % tbd(:,:)   = 0._JPRB
  scatt_aux_ad % delta(:,:) = 0._JPRB
  scatt_aux_ad % tau(:,:)   = 0._JPRB
  scatt_aux_ad % ext(:,:)   = 0._JPRB
  scatt_aux_ad % ssa(:,:)   = 0._JPRB
  scatt_aux_ad % asm(:,:)   = 0._JPRB
  scatt_aux_ad % lambda(:,:)= 0._JPRB
  scatt_aux_ad % h(:,:)     = 0._JPRB
  scatt_aux_ad % b0(:,:)    = 0._JPRB
  scatt_aux_ad % b1(:,:)    = 0._JPRB
  scatt_aux_ad % bn(:,:)    = 0._JPRB
  scatt_aux_ad % dz(:,:)    = 0._JPRB
  scatt_aux_ad % clw(:,:)   = 0._JPRB
  scatt_aux_ad % ciw(:,:)   = 0._JPRB
  scatt_aux_ad % rain(:,:)  = 0._JPRB
  scatt_aux_ad % sp(:,:)    = 0._JPRB
  transmission_ad % tau_surf      (:)   = 0._JPRB
  transmission_ad % tau_layer     (:,:) = 0._JPRB
  transmission_ad % od_singlelayer(:,:) = 0._JPRB

  !*  5.   Convert brightness temperatures to radiances
  Do i = 1, nfrequencies
     chan = channels(i)
     t_effective = coef_rttov%ff_bco(chan) + coef_rttov%ff_bcs(chan)*cld_radiance % bt(i)
     cld_radiance % total (i) = coef_rttov%planck1(chan) / &
          & ( Exp( coef_rttov%planck2(chan)/t_effective ) - 1.0_JPRB ) 
     t_effective_ad = ( coef_rttov%planck2(chan) * cld_radiance % total (i)       * &
                        & ( coef_rttov%planck1(chan) + cld_radiance % total (i) )    / &
                        & ( coef_rttov%planck1(chan) * t_effective**2 ))   * &
                      & cld_radiance_ad % total (i) 
     cld_radiance_ad % total (i) = 0._JPRB
     cld_radiance_ad % bt (i) = cld_radiance_ad % bt (i) + coef_rttov%ff_bcs(chan) * t_effective_ad
  End Do

  ! Save cloudy radiance/brightness temperature since they are overwritten in rttov_ad
  total_ref(:) = cld_radiance % total (:)
  bt_ref   (:) = cld_radiance % bt    (:)

  !*  4.   Combine clear and cloudy parts
  Do i = 1, nfrequencies
     ipf = lprofiles (i)
     scatt_aux_ad % ccmax(ipf) = scatt_aux_ad % ccmax(ipf) &
                               & + (zcld_radiance_bt (i) - radiance % bt_clear (i)) * cld_radiance_ad % out (i) 
     radiance_ad % out_clear (i)= radiance_ad % out_clear (i) &
                               & + (1._JPRB - scatt_aux % ccmax(ipf))   * cld_radiance_ad % out (i) 
     cld_radiance_ad % out (i)  = scatt_aux % ccmax(ipf)   * cld_radiance_ad % out (i)
  End Do

  !* 3.   Eddington (in temperature space)
  Call rttov_eddington_ad(  &
        & nfrequencies,      &! in
        & nchannels,         &! in
        & nprofiles,         &! in
        & lprofiles,         &! in
        & angles,            &! in
        & profiles,          &! in  
        & profiles_ad,       &! inout  
        & cld_profiles,      &! in  
        & coef_scatt,        &! in  
        & scatt_aux,         &! in
        & scatt_aux_ad,      &! inout
        & cld_radiance,      &! inout  
        & cld_radiance_ad)    ! inout   

  !*  2.   Initialisations for Eddington
  Call rttov_iniscatt_ad( &
        & nfrequencies,      &! in
        & nprofiles,         &! in
        & nchannels,         &! in
        & channels,          &! in
        & polarisations,     &! in
        & lprofiles,         &! in
        & profiles,          &! in 
        & profiles_ad,       &! inout
        & cld_profiles,      &! in
        & cld_profiles_ad,   &! inout
        & coef_rttov,        &! in  (frequencies mw)
        & coef_scatt,        &! in  
        & transmission,      &! in
        & transmission_ad,   &! inout
        & angles,            &! out
        & scatt_aux,         &! inout
        & scatt_aux_ad,      &! inout
        & cld_radiance,      &! inout  
        & cld_radiance_ad)    ! inout   

  switchrad = .true. ! input to RTTOV is BT
  radiance_ad%out(:)    = radiance_ad%out_clear(:)
  radiance_ad%total(:) = 0._JPRB
  radiance_ad%cloudy(:)= 0._JPRB
  radiance_ad%clear(:) = 0._JPRB
  radiance_ad%out_clear(:)  = 0._JPRB
  radiance_ad%bt_clear(:)  = 0._JPRB
  radiance_ad %bt(:) = 0._JPRB
  radiance_ad % overcast (:,:) = 0._JPRB

  !*         1.   Gas absorption

  Call rttov_ad( &
     & errorstatus,  &! out
     & nfrequencies,    &! in
     & nchannels,    &! in
     & nbtout,    &! in
     & nprofiles,    &! in
     & channels,     &! in
     & polarisations,     &! in
     & lprofiles,    &! in
     & profiles,     &! in
     & coef_rttov,   &! in
     & addcloud,     &! in
     & switchrad,    &! in
     & calcemiss,    &! in
     & emissivity,   &! inout
     & profiles_ad,     &! inout
     & emissivity_ad,   &! inout
     & transmission,    &! inout
     & transmission_ad, &! inout
     & radiance,        &! inout
     & radiance_ad     ) ! inout 

  If ( any( errorstatus(:) == errorstatus_fatal ) ) Then
     Write( errMessage, '( "error in rttov_ad")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',1,ZHOOK_HANDLE)
     Return
  End If

  ! Get correct values of cloudy radiance/brightness temperature
  cld_radiance % total (:) = total_ref(:)
  cld_radiance % bt    (:) = bt_ref   (:)

  ! deallocate radiance structure for overcast and dowcld arrays
  Deallocate( radiance % overcast      ,stat=alloc_status(1))
  Deallocate( scatt_aux % ccmax        ,stat=alloc_status(3))
  Deallocate( scatt_aux % ems_bnd      ,stat=alloc_status(4))
  Deallocate( scatt_aux % ref_bnd      ,stat=alloc_status(5))
  Deallocate( scatt_aux % ems_cld      ,stat=alloc_status(6))
  Deallocate( scatt_aux % ref_cld      ,stat=alloc_status(7))
  Deallocate( transmission % tau_surf  ,stat=alloc_status(8))
  Deallocate( transmission % tau_layer ,stat=alloc_status(9))
  Deallocate( transmission % od_singlelayer   ,stat=alloc_status(10))
  Deallocate( scatt_aux % tbd          ,stat=alloc_status(12))
  Deallocate( scatt_aux % mclayer      ,stat=alloc_status(14))
  Deallocate( scatt_aux % delta        ,stat=alloc_status(15))  
  Deallocate( scatt_aux % tau          ,stat=alloc_status(16)) 
  Deallocate( scatt_aux % ext          ,stat=alloc_status(17))   
  Deallocate( scatt_aux % ssa          ,stat=alloc_status(18))  
  Deallocate( scatt_aux % asm          ,stat=alloc_status(19))   
  Deallocate( scatt_aux % lambda       ,stat=alloc_status(20))  
  Deallocate( scatt_aux % h            ,stat=alloc_status(21)) 
  Deallocate( scatt_aux % b0           ,stat=alloc_status(22)) 
  Deallocate( scatt_aux % b1           ,stat=alloc_status(23)) 
  Deallocate( scatt_aux % bn           ,stat=alloc_status(24))
  Deallocate( scatt_aux % dz           ,stat=alloc_status(25)) 
  Deallocate( scatt_aux % clw          ,stat=alloc_status(26)) 
  Deallocate( scatt_aux % ciw          ,stat=alloc_status(27)) 
  Deallocate( scatt_aux % rain         ,stat=alloc_status(28)) 
  Deallocate( scatt_aux % sp           ,stat=alloc_status(29))
      
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "mem deallocation error")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',1,ZHOOK_HANDLE)
     Return
  End If

  Deallocate( radiance_ad % overcast      ,stat=alloc_status(1))
  Deallocate( scatt_aux_ad % ccmax        ,stat=alloc_status(3))
  Deallocate( scatt_aux_ad % ems_bnd      ,stat=alloc_status(4))
  Deallocate( scatt_aux_ad % ref_bnd      ,stat=alloc_status(5))
  Deallocate( scatt_aux_ad % ems_cld      ,stat=alloc_status(6))
  Deallocate( scatt_aux_ad % ref_cld      ,stat=alloc_status(7))
  Deallocate( transmission_ad % tau_surf  ,stat=alloc_status(8))
  Deallocate( transmission_ad % tau_layer ,stat=alloc_status(9))
  Deallocate( transmission_ad % od_singlelayer   ,stat=alloc_status(10))
  Deallocate( scatt_aux_ad % tbd          ,stat=alloc_status(12))
  Deallocate( scatt_aux_ad % delta        ,stat=alloc_status(15))  
  Deallocate( scatt_aux_ad % tau          ,stat=alloc_status(16)) 
  Deallocate( scatt_aux_ad % ext          ,stat=alloc_status(17))   
  Deallocate( scatt_aux_ad % ssa          ,stat=alloc_status(18))  
  Deallocate( scatt_aux_ad % asm          ,stat=alloc_status(19))   
  Deallocate( scatt_aux_ad % lambda       ,stat=alloc_status(20))  
  Deallocate( scatt_aux_ad % h            ,stat=alloc_status(21)) 
  Deallocate( scatt_aux_ad % b0           ,stat=alloc_status(22)) 
  Deallocate( scatt_aux_ad % b1           ,stat=alloc_status(23)) 
  Deallocate( scatt_aux_ad % bn           ,stat=alloc_status(24))
  Deallocate( scatt_aux_ad % dz           ,stat=alloc_status(25)) 
  Deallocate( scatt_aux_ad % clw          ,stat=alloc_status(26)) 
  Deallocate( scatt_aux_ad % ciw          ,stat=alloc_status(27)) 
  Deallocate( scatt_aux_ad % rain         ,stat=alloc_status(28)) 
  Deallocate( scatt_aux_ad % sp           ,stat=alloc_status(29))
      
  If( Any(alloc_status /= 0) ) Then
     errorstatus(:) = errorstatus_fatal
     Write( errMessage, '( "mem deallocation error")' )
     Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
     IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',1,ZHOOK_HANDLE)
     Return
  End If
  IF (LHOOK) CALL DR_HOOK('RTTOV_SCATT_AD',1,ZHOOK_HANDLE)

  !
End Subroutine rttov_scatt_ad
