!
Subroutine rttov_iniscatt_ad (&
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
      & coef_rttov,        &! in
      & coef_scatt,        &! in
      & transmission,      &! in
      & transmission_ad,   &! inout
      & angles,            &! out
      & scatt_aux,         &! inout
      & scatt_aux_ad,      &! inout
      & cld_radiance,      &! inout
      & cld_radiance_ad )   ! inout 

  !
  ! Description:
  ! AD of routine to
  ! Calculate some variables related to the input precipitation profile
  !
  ! Copyright:
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more painiscattrtners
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
  !   1.0    09/2002      Initial version (F. Chevallier)
  !   1.1    05/2003      RTTOV7.3 compatible (F. Chevallier)
  !   1.2    07/2003      + call iniedd
  !   1.3    03/2004      Added polarimetry code ( R Saunders)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       & rttov_coef           ,&
       & rttov_scatt_coef     ,&
       & transmission_type    ,&
       & geometry_Type        ,&
       & profile_scatt_aux    ,&
       & radiance_cloud_Type  ,&
       & profile_Type         ,&
       & profile_cloud_Type   
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


  ! Imported Parameters:
  Use rttov_const, Only:    &
       & errorstatus_fatal,   &
       & deg2rad,             &
       & gravity,             &
       & pressure_top,        &
       & rgp,                 &
       & rm,                  &
       & rho_rain,            &
       & rho_snow,            &
       & nangle_scatt,        &
       & mue_scatt,           &
       & weight_scatt,        &
       & ccthres 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies        ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels           ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: channels(nfrequencies)   ! Channel indices
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)  ! Profiles indices
  Integer(Kind=jpim),                  Intent(in)    :: polarisations(nchannels,3)  ! Polar indices
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)     ! Atmospheric profiles
  Type(profile_Type),       Intent(inout) :: profiles_ad(nprofiles)     ! Atmospheric profiles
  Type(rttov_coef),         Intent(in)    :: coef_rttov              ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt              ! RTTOV_SCATT Coefficients
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles) ! Cloud profiles on NWP levels
  Type(profile_cloud_Type), Intent(inout) :: cld_profiles_ad(nprofiles) ! Cloud profiles on NWP levels
  Type(transmission_Type),  Intent(in)    :: transmission            ! transmittances and od
  Type(transmission_Type),  Intent(inout) :: transmission_ad         ! transmittances and od
  Type(geometry_Type),      Intent(out)   :: angles(nprofiles)       ! angles
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux               ! auxiliary profile variables
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_ad            ! auxiliary profile variables
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance            ! radiances
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance_ad         ! radiances

  !local variables:
  Integer(Kind=jpim)            :: nwp_levels 
  Integer(Kind=jpim)            :: nrt_levels 
  Integer(Kind=jpim)            :: ilayer, i, ipf, iangle
  Integer(Kind=jpim)            :: errorstatus(nprofiles)  ! return flag
  Integer(Kind=jpim)            :: itmp(1)
  Real(Kind=jprb)               :: p1, p2, pm
  Real(Kind=jprb)               :: p1_ad, p2_ad, pm_ad
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1) % nlevels ) :: clw_scale, ciw_scale, rain_scale, sp_scale
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1) % nlevels ) :: presf      ! pressure levels [hPa]
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1)%nlevels +1) :: presfh     ! half-level NWP pressure levels [hPa]
  Real(Kind=jprb), Dimension( profiles(1) % nlevels )                :: presi      ! half-level RTTOV pressure levels [hPa]
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: opdpm
  Real(Kind=jprb), Dimension( nchannels, profiles(1) % nlevels )     :: opdpr
  Real(Kind=jprb), Dimension( nchannels )                            :: zod_up_cld ! opt. depth from top of the atmosphere 
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1) % nlevels ) :: presf_ad      ! pressure levels [hPa]
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1)%nlevels +1) :: presfh_ad     ! half-level NWP pressure levels [hPa]
  Real(Kind=jprb), Dimension( profiles(1) % nlevels )                :: presi_ad      ! half-level RTTOV pressure levels [hPa]
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: opdpm_ad
  Real(Kind=jprb), Dimension( nchannels, profiles(1) % nlevels )     :: opdpr_ad
  Real(Kind=jprb), Dimension( nchannels )                            :: zod_up_cld_ad ! opt. depth from top of the atmosphere 
  ! (with clouds)
  Real(Kind=jprb), Dimension( nchannels )                            :: emissivity   ! surface emissivity
  Real(Kind=jprb), Dimension( nchannels )                            :: reflectivity ! surface reflectivity
  Real(Kind=jprb), Dimension( nchannels )                            :: emissivity_ad   ! surface emissivity
  Real(Kind=jprb), Dimension( nchannels )                            :: reflectivity_ad ! surface reflectivity
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: ext1, ssa1, asm1
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: ext2, ssa2, asm2
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: ext3, ssa3, asm3
  Integer(Kind=jpim), Dimension(10)                                  :: alloc_status
  Logical, Dimension( nchannels )                         :: calcemiss
  Logical, Dimension( cld_profiles(1) % nlevels )         :: lcld
  Type(transmission_Type)                                 :: transmissioncld(0:nangle_scatt)       ! for transmittances with cloud
  Type(transmission_Type)                                 :: transmissioncld_ad    ! for transmittances with cloud
  Type(profile_Type)                                      :: prof_bnd              ! profile (for zenith angle only)
  Type(geometry_Type)                                     :: angles_bnd(nprofiles,1:nangle_scatt) ! angles
  Character (len=80) :: errMessage
  Character (len=15) :: NameOfRoutine = 'rttov_iniscatt '
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !
  !# Initialise
  !

IF (LHOOK) CALL DR_HOOK('RTTOV_INISCATT_AD',0,ZHOOK_HANDLE)
  nwp_levels = cld_profiles(1) % nlevels   
  nrt_levels = profiles(1) % nlevels

  alloc_status(:) = 0
  Do iangle = 0, nangle_scatt
    Allocate( transmissioncld(iangle)    % tau_surf ( nchannels ) ,stat= alloc_status(1))
    If( any(alloc_status /= 0) ) then
       errorstatus(1) = errorstatus_fatal
       Write( errMessage, '( "mem allocation error")' )
       Call Rttov_ErrorReport (errorstatus(1), errMessage, NameOfRoutine)
       Stop
    End If
  Enddo
  Allocate( transmissioncld_ad % tau_surf ( nchannels ) ,stat= alloc_status(2))
  If( any(alloc_status /= 0) ) then
     errorstatus(1) = errorstatus_fatal
     Write( errMessage, '( "mem allocation error")' )
     Call Rttov_ErrorReport (errorstatus(1), errMessage, NameOfRoutine)
     Stop
  End If

  scatt_aux % ext(:,:) = 0.0_JPRB
  scatt_aux % ssa(:,:) = 0.0_JPRB
  scatt_aux % asm(:,:) = 0.0_JPRB

  !# Security on user-defined pressures
  Do i = 1, nprofiles
    Do ilayer = 1, nwp_levels
      If ( cld_profiles(i) % p (ilayer) >= pressure_top ) Then
        presf(i,ilayer)  = cld_profiles(i) % p (ilayer)
      else
        presf(i,ilayer)  = pressure_top
      Endif
    Enddo
    Do ilayer = 1, nwp_levels + 1
      If ( cld_profiles(i) % ph (ilayer) >= pressure_top ) Then
        presfh(i,ilayer)  = cld_profiles(i) % ph (ilayer)
      else
        presfh(i,ilayer)  = pressure_top
      Endif
    Enddo
  Enddo

  !

  !# Set up geometric variables
  Do i = 1, nprofiles
     Call rttov_setgeometry( &
          & profiles(i),   &! in
          & coef_rttov,    &! in
          & angles(i) )     ! out 
  End Do

  !# Compute temperature at layer boundaries (K)
  Do i = 1, nprofiles
     scatt_aux % tbd(i,nwp_levels+1) = profiles(i) % s2m % t
     scatt_aux % tbd(i,1) = cld_profiles(i) % t(1)
  Enddo

  Do ilayer = 1, nwp_levels-1
     Do i = 1, nprofiles
        p1 = presf (i,ilayer+1)
        p2 = presf (i,ilayer  )
        pm = presfh(i,ilayer+1)
        scatt_aux % tbd(i,ilayer+1) = cld_profiles(i) % t(ilayer+1) +    &
             & (cld_profiles(i) % t(ilayer)-cld_profiles(i) % t(ilayer+1)) / &
             & log(p2/p1)*log(pm/p1) 
     Enddo
  Enddo

  !# Diagnose the horizontal clear-sky fraction

  scatt_aux % clw (:,:) = 0._JPRB
  scatt_aux % ciw (:,:) = 0._JPRB
  scatt_aux % rain(:,:) = 0._JPRB
  scatt_aux % sp  (:,:) = 0._JPRB

  scatt_aux % ccmax(:) = 0._JPRB
  Do i = 1, nprofiles

     !# Cloud mask == layers with liquid water
     lcld(:) = (cld_profiles(i) % clw(:) > 0._JPRB)
     scatt_aux % ccmax(i) = 0._JPRB
     If (Any(lcld)) scatt_aux % ccmax(i) = Maxval(cld_profiles(i) % cc(:), mask = lcld )

     !# Neglect cloudiness for smallest cloud coverage
     If (scatt_aux % ccmax(i) > ccthres) Then
        clw_scale (i,:) = cld_profiles(i) % clw (:) / scatt_aux % ccmax(i)
        ciw_scale (i,:) = cld_profiles(i) % ciw (:) / scatt_aux % ccmax(i)
        rain_scale(i,:) = cld_profiles(i) % rain(:) / scatt_aux % ccmax(i)
        sp_scale  (i,:) = cld_profiles(i) % sp  (:) / scatt_aux % ccmax(i)
     else
        clw_scale (i,:) = 0._JPRB
        ciw_scale (i,:) = 0._JPRB
        rain_scale(i,:) = 0._JPRB
        sp_scale  (i,:) = 0._JPRB
     Endif
  Enddo

  !# Compute nadir heights (km)
  Do ilayer = nwp_levels,1,-1
     Do i = 1, nprofiles
        p1 = presfh(i,ilayer+1)
        p2 = presfh(i,ilayer  )
        scatt_aux % dz(i,ilayer) = -1._JPRB *rgp /gravity /rm *Log(p2/p1) *  &
     & cld_profiles(i) % t(ilayer) / 1000._JPRB 
     Enddo
  Enddo

  !# Interpolate optical depths (at nadir and in hPa-1) to model levels
  presi(1) = (profiles(1) % p(1) + pressure_top) / 2._JPRB
  Do ilayer = 2, nrt_levels
     presi(ilayer) = (profiles(1) % p(ilayer) + profiles(1) % p(ilayer-1)) / 2._JPRB
  Enddo
  Do i = 1, nchannels
     opdpr(i,1) = transmission % od_singlelayer(1,i) / (profiles(1) % p(1) - pressure_top)
     Do ilayer = 2, nrt_levels
        opdpr(i,ilayer) = transmission % od_singlelayer(ilayer,i) / &
             & (profiles(1) % p(ilayer) - profiles(1) % p(ilayer-1)) 
     Enddo
  Enddo

  Do i = 1, nfrequencies
     ipf = lprofiles(i)
     Call rttov_intex (nrt_levels, nwp_levels, presi, presf(ipf,:), opdpr(i,:), opdpm(i,:))
  Enddo

  !# Change units
  Do ilayer = 1,nwp_levels

     !# optical depths in km-1 and at nadir
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        scatt_aux % ext(i,ilayer) = opdpm(i,ilayer) &
             & * (presfh(ipf,ilayer+1) - presfh(ipf,ilayer)) &
             & / scatt_aux % dz(ipf,ilayer) * angles(ipf) % coszen 
        !# remove null o.d.
        If ( scatt_aux % ext(i,ilayer) < 1.e-10_JPRB) scatt_aux % ext(i,ilayer) = 1.e-10_JPRB
     Enddo
     !# condensate from g/g to g.m-3
     Do i = 1, nprofiles
        scatt_aux % clw(i,ilayer) = clw_scale(i,ilayer) * presf(i,ilayer) * 100._JPRB * &
             & rm / rgp / cld_profiles(i) % t(ilayer) * 1000._JPRB 
        scatt_aux % ciw(i,ilayer) = ciw_scale(i,ilayer) * presf(i,ilayer) * 100._JPRB * &
             & rm / rgp / cld_profiles(i) % t(ilayer) * 1000._JPRB 
     Enddo
     !# rates from kg/(m2.s) to mm.s-1
     rain_scale(:,ilayer) = rain_scale(:,ilayer) / rho_rain
     sp_scale  (:,ilayer) = sp_scale  (:,ilayer) / rho_snow

     !# rates from mm.s-1 to mm.h-1
     rain_scale(:,ilayer) = rain_scale(:,ilayer) * 3600._JPRB 
     sp_scale  (:,ilayer) = sp_scale  (:,ilayer) * 3600._JPRB

     !# rates (mm.h-1) to water content (g.m-3)
     !# fit to cloud model
     scatt_aux % rain(:,ilayer)=(rain_scale(:,ilayer)*coef_scatt%conv_rain(1))**(coef_scatt%conv_rain(2)) 
     scatt_aux % sp  (:,ilayer)=(sp_scale(:,ilayer) * coef_scatt%conv_sp(1))**(coef_scatt%conv_sp(2))
  Enddo

  ext1(:,:) = scatt_aux % ext(:,:)
  ssa1(:,:) = scatt_aux % ssa(:,:)
  asm1(:,:) = scatt_aux % asm(:,:)

  !# Cloud/rain absorption/scattering parameters
  Call rttov_mieproc (&
       & nprofiles,         &! in
       & nfrequencies,      &! in
       & nchannels,         &! in
       & lprofiles,         &! in
       & channels,          &! in
       & nwp_levels,        &! in
       & cld_profiles,      &! in
       & coef_rttov,        &! in
       & coef_scatt,        &! in
       & scatt_aux,         &! inout
       & cld_radiance)       ! inout 

  ext2(:,:) = scatt_aux % ext(:,:)
  ssa2(:,:) = scatt_aux % ssa(:,:)
  asm2(:,:) = scatt_aux % asm(:,:)

  !# Scattering parameters for eddington calculation
  Call rttov_iniedd(  &
       & nwp_levels,    &! in
       & nprofiles ,    &! in
       & nfrequencies,  &! in
       & nchannels ,    &! in
       & lprofiles ,    &! in
       & coef_scatt,    &! in
       & angles    ,    &! in
       & scatt_aux)      ! inout 

  ext3(:,:) = scatt_aux % ext(:,:)
  ssa3(:,:) = scatt_aux % ssa(:,:)
  asm3(:,:) = scatt_aux % asm(:,:)

  !
  !# Emissivities
  !

  !# Compute surface emissivity using total od
  zod_up_cld(:) = 0._JPRB
  Do ilayer = 1, nwp_levels
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        zod_up_cld(i) = zod_up_cld(i) + &
             & scatt_aux % ext(i,ilayer) * scatt_aux % dz(ipf,ilayer) / angles(ipf) % coszen 
     Enddo
  Enddo
  transmissioncld(0) % tau_surf(:) = Exp(-zod_up_cld(:))

  calcemiss(:) = .true.
  Call rttov_calcemis_mw( &
       & profiles,             &! in
       & angles,               &! in
       & coef_rttov,           &! in
       & nfrequencies,         &! in
       & nchannels,            &! in
       & nprofiles,            &! in
       & channels,             &! in
       & polarisations,        &! in
       & lprofiles,            &! in
       & transmissioncld(0),      &! in
       & calcemiss,            &! in
       & scatt_aux % ems_cld,  &! inout
       & scatt_aux % ref_cld,  &! out
       & errorstatus          ) ! inout 

  !# Compute the emissivity over pi for boundary conditions
  scatt_aux % ems_bnd(:) = 0._JPRB
  Do iangle = 1, nangle_scatt /2 - 3
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        transmissioncld(iangle)%tau_surf(i) = Exp(-zod_up_cld(i)*angles(ipf)%coszen/mue_scatt(iangle))
     Enddo
     prof_bnd % zenangle = Acos( mue_scatt(iangle) ) / deg2rad
     Call rttov_setgeometry( &
          & prof_bnd,          &! in
          & coef_rttov,        &! in
          & angles_bnd(1,iangle) )     ! out 
     If (nprofiles > 1)  angles_bnd(2:nprofiles,iangle) = angles_bnd(1,iangle)

     Call rttov_calcemis_mw( &
          & profiles,             &! in
          & angles_bnd(:,iangle),           &! in
          & coef_rttov,           &! in
          & nfrequencies,         &! in
          & nchannels,            &! in
          & nprofiles,            &! in
          & channels,             &! in
          & polarisations,        &! in
          & lprofiles,            &! in
          & transmissioncld(iangle),      &! in
          & calcemiss,            &! in
          & emissivity,           &! inout
          & reflectivity,         &! out
          & errorstatus          ) ! inout 

     scatt_aux % ems_bnd(:) = scatt_aux % ems_bnd(:) + &
             & 2._JPRB * emissivity(:) * weight_scatt(iangle) * mue_scatt(iangle) 
  Enddo

  !# Validity domain of fastem v2 for angle < 64 deg
  Do iangle = nangle_scatt /2 - 2, nangle_scatt /2
     scatt_aux % ems_bnd(:) = scatt_aux % ems_bnd(:) + &
             & emissivity(:) * weight_scatt(iangle) * mue_scatt(iangle) 
  Enddo

  !# Compute the reflectivity over pi >> for boundary conditions
  scatt_aux % ref_bnd(:) = 1._JPRB - scatt_aux % ems_bnd(:)

  !#
  !# Start of AD computations
  !#

  !# Compute the reflectivity over pi >> for boundary conditions
  scatt_aux_ad % ems_bnd(:) = scatt_aux_ad % ems_bnd(:) - scatt_aux_ad % ref_bnd(:)
  scatt_aux_ad % ref_bnd(:) = 0._JPRB

  !# Validity domain of fastem v2 for angle < 64 deg
  emissivity_ad(:) = 0._JPRB
  Do iangle = nangle_scatt /2 - 2, nangle_scatt /2
     emissivity_ad(:) = emissivity_ad(:)+weight_scatt(iangle)*mue_scatt(iangle)*scatt_aux_ad % ems_bnd(:) 
  Enddo

  !# Compute the emissivity over pi for boundary conditions
  zod_up_cld_ad(:) = 0._JPRB
  Do iangle = nangle_scatt /2 - 3, 1, -1
     emissivity_ad(:) = emissivity_ad(:) + 2._JPRB * weight_scatt(iangle)*mue_scatt(iangle) &
                        & * scatt_aux_ad % ems_bnd(:) 
     reflectivity_ad(:) = 0._JPRB
     transmissioncld_ad % tau_surf(:) = 0._JPRB

     Call rttov_calcemis_mw_ad( &
          & profiles,             &! in
          & profiles_ad,          &! inout
          & angles_bnd(:,iangle),   &! in
          & coef_rttov,           &! in
          & nfrequencies,         &! in
          & nchannels,            &! in
          & nprofiles,            &! in
          & channels,             &! in
          & polarisations,        &! in
          & lprofiles,            &! in
          & transmissioncld(iangle),      &! in
          & transmissioncld_ad,   &! in
          & calcemiss,            &! in
          & emissivity_ad,        &! inout
          & reflectivity_ad)     ! inout 

     emissivity_ad(:) = 0._JPRB

     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        zod_up_cld_ad(i) = zod_up_cld_ad(i) - &
          & transmissioncld_ad % tau_surf(i) * angles(ipf) % coszen / mue_scatt(iangle) * &
          & transmissioncld(iangle) % tau_surf(i)  
     Enddo
  Enddo
  scatt_aux_ad % ems_bnd(:) = 0._JPRB

  !# Compute surface emissivity using total od

  transmissioncld_ad % tau_surf(:) = 0._JPRB
  Call rttov_calcemis_mw_ad( &
          & profiles,             &! in
          & profiles_ad,          &! inout
          & angles,               &! in
          & coef_rttov,           &! in
          & nfrequencies,         &! in
          & nchannels,            &! in
          & nprofiles,            &! in
          & channels,             &! in
          & polarisations,        &! in
          & lprofiles,            &! in
          & transmissioncld(0),   &! in
          & transmissioncld_ad,   &! in
          & calcemiss,            &! in
          & scatt_aux_ad % ems_cld,        &! inout
          & scatt_aux_ad % ref_cld)     ! inout 

  scatt_aux_ad % ems_cld(:) = 0._JPRB
  scatt_aux_ad % ref_cld(:) = 0._JPRB
  zod_up_cld_ad(:) = zod_up_cld_ad(:)-transmissioncld_ad % tau_surf(:)*transmissioncld(0) % tau_surf(:)
  transmissioncld_ad % tau_surf(:) = 0._JPRB
  Do ilayer = 1, nwp_levels
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        scatt_aux_ad % ext(i,ilayer) = scatt_aux_ad % ext(i,ilayer) + zod_up_cld_ad(i) *&
        & scatt_aux % dz(ipf,ilayer) / angles(ipf) % coszen 
        scatt_aux_ad % dz(ipf,ilayer) = scatt_aux_ad % dz(ipf,ilayer)+ zod_up_cld_ad(i) * &
        & scatt_aux % ext(i,ilayer) / angles(ipf) % coszen 
     Enddo
  Enddo
  zod_up_cld_ad(:) = 0._JPRB

  scatt_aux % ext(:,:) = ext2(:,:) 
  scatt_aux % ssa(:,:) = ssa2(:,:) 
  scatt_aux % asm(:,:) = asm2(:,:) 

  !# Scattering parameters for eddington calculation
  Call rttov_iniedd_ad(  &
       & nwp_levels,    &! in
       & nprofiles ,    &! in
       & nfrequencies,  &! in
       & nchannels ,    &! in
       & lprofiles ,    &! in
       & coef_scatt,    &! in
       & angles    ,    &! in
       & scatt_aux ,    &! inout
       & scatt_aux_ad)   ! inout 

  !# Cloud/rain absorption/scattering parameters

  scatt_aux % ext(:,:) = ext2(:,:) 
  scatt_aux % ssa(:,:) = ssa2(:,:) 
  scatt_aux % asm(:,:) = asm2(:,:) 

  Call rttov_mieproc_ad (&
       & nprofiles,         &! in
       & nfrequencies,      &! in
       & nchannels,         &! in
       & lprofiles,         &! in
       & channels,          &! in
       & nwp_levels,        &! in
       & cld_profiles,      &! in
       & cld_profiles_ad,   &! in
       & coef_rttov,        &! in
       & coef_scatt,        &! in
       & scatt_aux,         &! inout
       & scatt_aux_ad,      &! inout
       & cld_radiance)       ! inout 

  !# Change units
  presfh_ad(:,:) = 0._JPRB
  presf_ad(:,:) = 0._JPRB
  Do ilayer = 1,nwp_levels

     !# rates (mm.h-1) to water content (g.m-3)
     !# fit to cloud model
     Where ( scatt_aux % rain(:,ilayer) > 0.0_JPRB) &
       & scatt_aux_ad % rain(:,ilayer) = scatt_aux_ad % rain(:,ilayer) &
          & * (coef_scatt%conv_rain(2)) *(rain_scale(:,ilayer)**(coef_scatt%conv_rain(2)-1._JPRB))&
          & * (coef_scatt%conv_rain(1))**(coef_scatt%conv_rain(2)) 
     Where ( scatt_aux % sp(:,ilayer) > 0.0_JPRB) &
       & scatt_aux_ad % sp(:,ilayer) = scatt_aux_ad % sp(:,ilayer) &
          & * (coef_scatt%conv_sp(2)) *(sp_scale(:,ilayer)**(coef_scatt%conv_sp(2)-1._JPRB)) * &
            & (coef_scatt%conv_sp(1))**(coef_scatt%conv_sp(2)) 

     !# rates from mm.s-1 to mm.h-1
     scatt_aux_ad % rain(:,ilayer) = scatt_aux_ad % rain(:,ilayer) * 3600._JPRB 
     scatt_aux_ad % sp  (:,ilayer) = scatt_aux_ad % sp  (:,ilayer) * 3600._JPRB

     !# rates from kg/(m2.s) to mm.s-1
     scatt_aux_ad % rain(:,ilayer) = scatt_aux_ad % rain(:,ilayer) / rho_rain
     scatt_aux_ad % sp(:,ilayer) = scatt_aux_ad % sp(:,ilayer) / rho_snow

     !# condensate from g/g to g.m-3
     Do i = 1, nprofiles
       presf_ad(i,ilayer) = presf_ad(i,ilayer) &
          & + clw_scale(i,ilayer) * 100._JPRB * rm / rgp /cld_profiles(i) % t(ilayer) * &
          & 1000._JPRB * scatt_aux_ad % clw (i,ilayer) 
       cld_profiles_ad(i) % t(ilayer) = cld_profiles_ad(i) % t(ilayer) &
          & - clw_scale(i,ilayer) * presf(i,ilayer) * 100._JPRB * rm / rgp &
            & / (cld_profiles(i) % t(ilayer) * cld_profiles(i) %t(ilayer)) * 1000._JPRB * &
           & scatt_aux_ad % clw (i,ilayer) 
       scatt_aux_ad % clw (i,ilayer) = presf(i,ilayer) * 100._JPRB *rm / rgp / &
         & cld_profiles(i) % t(ilayer) * 1000._JPRB * scatt_aux_ad % clw(i,ilayer) 
       presf_ad(i,ilayer) = presf_ad(i,ilayer) &
          & + ciw_scale(i,ilayer) * 100._JPRB * rm / rgp /cld_profiles(i) % t(ilayer) * &
       & 1000._JPRB * scatt_aux_ad % ciw (i,ilayer) 
       cld_profiles_ad(i) % t(ilayer) = cld_profiles_ad(i) % t(ilayer) &
          & - ciw_scale(i,ilayer) * presf(i,ilayer) * 100._JPRB * rm / rgp &
            & / (cld_profiles(i) % t(ilayer) * cld_profiles(i) %t(ilayer)) * 1000._JPRB * &
       & scatt_aux_ad % ciw (i,ilayer) 
       scatt_aux_ad % ciw (i,ilayer) = presf(i,ilayer) * 100._JPRB *rm / rgp / &
            & cld_profiles(i) % t(ilayer) * 1000._JPRB * scatt_aux_ad % ciw(i,ilayer) 
     Enddo

     !# optical depths in km-1 and at nadir
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        scatt_aux % ext(i,ilayer) = opdpm(i,ilayer) &
             & * (presfh(ipf,ilayer+1) - presfh(ipf,ilayer)) &
             & / scatt_aux % dz(ipf,ilayer) * angles(ipf) % coszen 
        !# remove null o.d.
        If ( scatt_aux % ext(i,ilayer) < 1.e-10_JPRB) scatt_aux_ad % ext(i,ilayer) = 0._JPRB
        opdpm_ad(i,ilayer) = &
          & (presfh(ipf,ilayer+1) - presfh(ipf,ilayer)) / scatt_aux %dz(ipf,ilayer) * &
           & angles(ipf) % coszen * scatt_aux_ad % ext(i,ilayer) 
        presfh_ad(ipf,ilayer+1) = presfh_ad(ipf,ilayer+1) + &
           & opdpm(i,ilayer) / scatt_aux % dz(ipf,ilayer) * angles(ipf) % coszen * scatt_aux_ad % ext(i,ilayer) 
        presfh_ad(ipf,ilayer) = presfh_ad(ipf,ilayer) - &
           & opdpm(i,ilayer) / scatt_aux % dz(ipf,ilayer) * angles(ipf) % coszen * scatt_aux_ad % ext(i,ilayer) 
        scatt_aux_ad % dz(ipf,ilayer) = scatt_aux_ad % dz(ipf,ilayer) - &
            & opdpm(i,ilayer) * (presfh(ipf,ilayer+1) - presfh(ipf,ilayer)) * angles(ipf) % coszen &
           & / scatt_aux % dz(ipf,ilayer) / scatt_aux % dz(ipf,ilayer) * scatt_aux_ad % ext(i,ilayer) 
        scatt_aux_ad % ext(i,ilayer) = 0._JPRB
     Enddo

  Enddo

  !# Interpolate optical depths (at nadir and in hPa-1) to model levels
  opdpr_ad(:,:) = 0._JPRB
  presi_ad(:) = 0._JPRB
  Do i = 1, nfrequencies
     ipf = lprofiles(i)
     Call rttov_intex_ad (nrt_levels, nwp_levels, presi_ad&
                        & , presf_ad(ipf,:), opdpr_ad(i,:), opdpm_ad(i,:)&
                        & , presi, presf(ipf,:), opdpr(i,:), opdpm(i,:)) 
  Enddo

  Do i = 1, nchannels
     Do ilayer = 2, nrt_levels
        transmission_ad % od_singlelayer(ilayer,i) = transmission_ad % od_singlelayer(ilayer,i) + &
          & opdpr_ad(i,ilayer) / (profiles(1) % p(ilayer) - profiles(1) % p(ilayer-1)) 
     Enddo
     transmission_ad % od_singlelayer(1,i) = transmission_ad % od_singlelayer(1,i) + &
          & opdpr_ad(i,1) / (profiles(1) % p(1) - pressure_top) 
  Enddo

  !# Compute nadir heights (km)
  Do ilayer = 1, nwp_levels
     Do i = 1, nprofiles
        p1 = presfh(i,ilayer+1)
        p2 = presfh(i,ilayer  )
        p2_ad = -1._JPRB *rgp /gravity /rm / p2 * cld_profiles(i)%t(ilayer)/1000._JPRB*scatt_aux_ad % dz(i,ilayer)
        p1_ad = rgp /gravity /rm /p1 * cld_profiles(i) % t(ilayer) / 1000._JPRB * scatt_aux_ad % dz(i,ilayer)
        cld_profiles_ad(i) % t(ilayer) = cld_profiles_ad(i) %t(ilayer) - rgp /gravity /rm *Log(p2/p1) / &
          & 1000._JPRB * scatt_aux_ad % dz(i,ilayer) 
        scatt_aux_ad % dz(i,ilayer) = 0._JPRB
        presfh_ad(i,ilayer) = presfh_ad(i,ilayer) + p2_ad
        presfh_ad(i,ilayer+1) = presfh_ad(i,ilayer+1) + p1_ad
     Enddo
  Enddo

  !# Diagnose the horizontal clear-sky fraction

  Do i = 1, nprofiles

     !# Cloud mask == layers with liquid water
     lcld(:) = (cld_profiles(i) % clw(:) > 0._JPRB)
     !# Neglect cloudiness for smallest cloud coverage
     If (scatt_aux % ccmax(i) > ccthres) Then
        cld_profiles_ad(i) % clw (:) = cld_profiles_ad(i) % clw (:) + scatt_aux_ad % clw (i,:) / scatt_aux % ccmax(i)
        cld_profiles_ad(i) % ciw (:) = cld_profiles_ad(i) % ciw (:) + scatt_aux_ad % ciw (i,:) / scatt_aux % ccmax(i)
        cld_profiles_ad(i) % rain(:) = cld_profiles_ad(i) % rain(:) + scatt_aux_ad % rain(i,:) / scatt_aux % ccmax(i)
        cld_profiles_ad(i) % sp  (:) = cld_profiles_ad(i) % sp  (:) + scatt_aux_ad % sp  (i,:) / scatt_aux % ccmax(i)
        Do ilayer = 1, nwp_levels
          scatt_aux_ad % ccmax(i) = scatt_aux_ad % ccmax(i) - &
                & ( cld_profiles(i) % clw (ilayer) * scatt_aux_ad % clw (i,ilayer) &
                & + cld_profiles(i) % ciw (ilayer) * scatt_aux_ad % ciw (i,ilayer) &
                & + cld_profiles(i) % rain(ilayer) * scatt_aux_ad % rain(i,ilayer) &
                & + cld_profiles(i) % sp  (ilayer) * scatt_aux_ad % sp  (i,ilayer) &
                & ) / scatt_aux % ccmax(i) / scatt_aux % ccmax(i) 
        Enddo
     else
        cld_profiles_ad(i) % clw (:) = 0._JPRB
        cld_profiles_ad(i) % ciw (:) = 0._JPRB
        cld_profiles_ad(i) % rain (:) = 0._JPRB
        cld_profiles_ad(i) % sp (:) = 0._JPRB
     Endif
     If (Any(lcld)) Then
        itmp = Maxloc( cld_profiles(i) % cc(:) , mask = lcld )
        cld_profiles_ad(i) % cc(itmp(1)) = cld_profiles_ad(i) % cc(itmp(1)) + scatt_aux_ad % ccmax(i)
     Endif
  Enddo
  scatt_aux_ad % clw (:,:) = 0._JPRB
  scatt_aux_ad % ciw (:,:) = 0._JPRB
  scatt_aux_ad % rain(:,:) = 0._JPRB
  scatt_aux_ad % sp  (:,:) = 0._JPRB
  scatt_aux_ad % ccmax(:) = 0._JPRB

  !# Compute temperature at layer boundaries (K)
  Do ilayer = 1, nwp_levels-1
     Do i = 1, nprofiles
        p1 = presf (i,ilayer+1)
        p2 = presf (i,ilayer  )
        pm = presfh(i,ilayer+1)
        cld_profiles_ad(i) % t(ilayer+1) = cld_profiles_ad(i) % t(ilayer+1) + scatt_aux_ad % tbd(i,ilayer+1) &
              & - 1._JPRB/Log(p2/p1)*Log(pm/p1) * scatt_aux_ad % tbd(i,ilayer+1) 
        cld_profiles_ad(i) % t(ilayer)   = cld_profiles_ad(i) % t(ilayer) &
              & + 1._JPRB/Log(p2/p1)*Log(pm/p1) * scatt_aux_ad % tbd(i,ilayer+1) 
        p1_ad = &
           & (cld_profiles(i) % t(ilayer) - cld_profiles(i) % t(ilayer+1)) &
               & / (Log(p2/p1)*Log(p2/p1)) / p1 *Log(pm/p1) * scatt_aux_ad % tbd(i,ilayer+1) &
          & -(cld_profiles(i) % t(ilayer) - cld_profiles(i) % t(ilayer+1)) &
               & / Log(p2/p1) /p1 * scatt_aux_ad % tbd(i,ilayer+1) 
        p2_ad = &
           & - (cld_profiles(i) % t(ilayer) - cld_profiles(i) % t(ilayer+1))*Log(pm/p1) &
               & /(Log(p2/p1)*Log(p2/p1)) / p2 * scatt_aux_ad % tbd(i,ilayer+1) 
        pm_ad = &
           & (cld_profiles(i) % t(ilayer)-cld_profiles(i) % t(ilayer+1))/Log(p2/p1)/pm*scatt_aux_ad % tbd(i,ilayer+1) 
        scatt_aux_ad % tbd(i,ilayer+1) = 0._JPRB
        presf_ad(i,ilayer+1) = presf_ad(i,ilayer+1) + p1_ad
        presf_ad(i,ilayer  ) = presf_ad(i,ilayer  ) + p2_ad
        presfh_ad(i,ilayer+1) = presfh_ad(i,ilayer+1) + pm_ad
     Enddo
  Enddo

  Do i = 1, nprofiles
     profiles_ad(i) % s2m % t = profiles_ad(i) % s2m % t + scatt_aux_ad % tbd(i,nwp_levels+1) 
     cld_profiles_ad(i) % t(1) = cld_profiles_ad(i) % t(1) + scatt_aux_ad % tbd(i,1) 
  Enddo
  scatt_aux_ad % tbd(:,:) = 0._JPRB

  !# Security on user-defined pressures
  Do i = 1, nprofiles
    Do ilayer = 1, nwp_levels
      If ( cld_profiles(i) % p (ilayer) >= pressure_top ) &
         & cld_profiles_ad(i) % p (ilayer) = cld_profiles_ad(i) % p (ilayer) + presf_ad(i,ilayer) 
    Enddo
    Do ilayer = 1, nwp_levels + 1
      If ( cld_profiles(i) % ph (ilayer) >= pressure_top ) &
         & cld_profiles_ad(i) % ph (ilayer) = cld_profiles_ad(i) % ph (ilayer) + presfh_ad(i,ilayer) 
    Enddo
  Enddo

  scatt_aux % ext(:,:) = ext3(:,:) 
  scatt_aux % ssa(:,:) = ssa3(:,:) 
  scatt_aux % asm(:,:) = asm3(:,:) 

  !# Deallocate
  alloc_status(:) = 0
  Do iangle = 0, nangle_scatt
    Deallocate( transmissioncld(iangle) % tau_surf ,stat= alloc_status(1))
    If( any(alloc_status /= 0) ) then
       errorstatus(1) = errorstatus_fatal
       Write( errMessage, '( "mem deallocation error")' )
       Call Rttov_ErrorReport (errorstatus(1), errMessage, NameOfRoutine)
       Stop
    End If
  Enddo
  Deallocate( transmissioncld_ad % tau_surf ,stat= alloc_status(2))
  If( any(alloc_status /= 0) ) then
     errorstatus(1) = errorstatus_fatal
     Write( errMessage, '( "mem deallocation error")' )
     Call Rttov_ErrorReport (errorstatus(1), errMessage, NameOfRoutine)
     Stop
  End If
IF (LHOOK) CALL DR_HOOK('RTTOV_INISCATT_AD',1,ZHOOK_HANDLE)

End Subroutine rttov_iniscatt_ad
