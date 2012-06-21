!
Subroutine rttov_iniscatt_tl (&
      & nfrequencies,      &! in
      & nprofiles,         &! in
      & nchannels,         &! in
      & channels,          &! in
      & polarisations,     &! in
      & lprofiles,         &! in
      & profiles,          &! in  
      & profiles_tl,       &! in  
      & cld_profiles,      &! in 
      & cld_profiles_tl,   &! in 
      & coef_rttov,        &! in
      & coef_scatt,        &! in
      & transmission,      &! in
      & transmission_tl,      &! in
      & angles,            &! out
      & scatt_aux,         &! inout
      & scatt_aux_tl,      &! inout
      & cld_radiance,      &! inout
      & cld_radiance_tl )   ! inout 

  !
  ! Description:
  ! Calculates some variables related to the input precipitation profile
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
  !   1.3    03/2004      Added polarimetry option (R. Saunders) 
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
       & weight_scatt,        &
       & mue_scatt,           &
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
  Integer(Kind=jpim),                  Intent(in)    :: polarisations(nchannels,3)  ! Polarisation indices
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)     ! Atmospheric profiles
  Type(profile_Type),       Intent(in)    :: profiles_tl(nprofiles)     ! Atmospheric profiles
  Type(rttov_coef),         Intent(in)    :: coef_rttov              ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt              ! RTTOV_SCATT Coefficients
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles) ! Cloud profiles on NWP levels
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles_tl(nprofiles) ! Cloud profiles on NWP levels
  Type(transmission_Type),  Intent(in)    :: transmission            ! transmittances and od
  Type(transmission_Type),  Intent(in)    :: transmission_tl         ! transmittances and od
  Type(geometry_Type),      Intent(out)   :: angles(nprofiles)       ! angles
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux               ! auxiliary profile variables
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_tl            ! auxiliary profile variables
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance            ! radiances
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance_tl         ! radiances

  !local variables:
  Integer(Kind=jpim)            :: nwp_levels 
  Integer(Kind=jpim)            :: nrt_levels 
  Integer(Kind=jpim)            :: ilayer, i, ipf, iangle
  Integer(Kind=jpim)            :: errorstatus(nprofiles)  ! return flag
  Integer(Kind=jpim)            :: itmp(1)
  Real(Kind=jprb)               :: p1, p2, pm
  Real(Kind=jprb)               :: p1_tl, p2_tl, pm_tl
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1) % nlevels ) :: presf      ! pressure levels [hPa]
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1)%nlevels +1) :: presfh     ! half-level NWP pressure levels [hPa]
  Real(Kind=jprb), Dimension( profiles(1) % nlevels )                :: presi      ! half-level RTTOV pressure levels [hPa]
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: opdpm
  Real(Kind=jprb), Dimension( nchannels, profiles(1) % nlevels )     :: opdpr
  Real(Kind=jprb), Dimension( nchannels )                            :: zod_up_cld ! opt. depth from top of the atmosphere 
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1) % nlevels ) :: presf_tl      ! pressure levels [hPa]
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1)%nlevels +1) :: presfh_tl     ! half-level NWP pressure levels [hPa]
  Real(Kind=jprb), Dimension( profiles(1) % nlevels )                :: presi_tl      ! half-level RTTOV pressure levels [hPa]
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: opdpm_tl
  Real(Kind=jprb), Dimension( nchannels, profiles(1) % nlevels )     :: opdpr_tl
  Real(Kind=jprb), Dimension( nchannels )                            :: zod_up_cld_tl ! opt. depth from top of the atmosphere 
  ! (with clouds)
  Real(Kind=jprb), Dimension( nchannels )                            :: emissivity   ! surface emissivity
  Real(Kind=jprb), Dimension( nchannels )                            :: reflectivity ! surface reflectivity
  Real(Kind=jprb), Dimension( nchannels )                            :: emissivity_tl   ! surface emissivity
  Real(Kind=jprb), Dimension( nchannels )                            :: reflectivity_tl ! surface reflectivity
  Integer(Kind=jpim), Dimension(10)                                  :: alloc_status
  Logical, Dimension( nchannels )                         :: calcemiss
  Logical, Dimension( cld_profiles(1) % nlevels )         :: lcld
  Type(transmission_Type)                                 :: transmissioncld       ! for transmittances with cloud
  Type(transmission_Type)                                 :: transmissioncld_tl    ! for transmittances with cloud
  Type(profile_Type)                                      :: prof_bnd              ! profile (for zenith angle only)
  Type(geometry_Type)                                     :: angles_bnd(nprofiles) ! angles
  Character (len=80) :: errMessage
  Character (len=15) :: NameOfRoutine = 'rttov_iniscatt '
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !
  !# Initialise
  !

IF (LHOOK) CALL DR_HOOK('RTTOV_INISCATT_TL',0,ZHOOK_HANDLE)
  nwp_levels = cld_profiles(1) % nlevels   
  nrt_levels = profiles(1) % nlevels

  alloc_status(:) = 0
  Allocate( transmissioncld    % tau_surf ( nchannels ) ,stat= alloc_status(1))
  Allocate( transmissioncld_tl % tau_surf ( nchannels ) ,stat= alloc_status(2))
  If( any(alloc_status /= 0) ) then
     errorstatus(1) = errorstatus_fatal
     Write( errMessage, '( "mem allocation error")' )
     Call Rttov_ErrorReport (errorstatus(1), errMessage, NameOfRoutine)
     Stop
  End If

  scatt_aux % ext(:,:) = 0.0_JPRB
  scatt_aux % ssa(:,:) = 0.0_JPRB
  scatt_aux % asm(:,:) = 0.0_JPRB
  scatt_aux_tl % ext(:,:) = 0.0_JPRB
  scatt_aux_tl % ssa(:,:) = 0.0_JPRB
  scatt_aux_tl % asm(:,:) = 0.0_JPRB

  !# Security on user-defined pressures
  Do i = 1, nprofiles
    Do ilayer = 1, nwp_levels
      If ( cld_profiles(i) % p (ilayer) >= pressure_top ) Then
        presf_tl(i,ilayer)  = cld_profiles_tl(i) % p (ilayer)
        presf(i,ilayer)  = cld_profiles(i) % p (ilayer)
      else
        presf_tl(i,ilayer)  = 0._JPRB
        presf(i,ilayer)  = pressure_top
      Endif
    Enddo
    Do ilayer = 1, nwp_levels + 1
      If ( cld_profiles(i) % ph (ilayer) >= pressure_top ) Then
        presfh_tl(i,ilayer)  = cld_profiles_tl(i) % ph (ilayer)
        presfh(i,ilayer)  = cld_profiles(i) % ph (ilayer)
      else
        presfh_tl(i,ilayer)  = 0._JPRB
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
     scatt_aux_tl % tbd(i,nwp_levels+1) = profiles_tl(i) % s2m % t
     scatt_aux % tbd(i,nwp_levels+1) = profiles(i) % s2m % t
     scatt_aux_tl % tbd(i,1) = cld_profiles_tl(i) % t(1)
     scatt_aux % tbd(i,1) = cld_profiles(i) % t(1)
  Enddo

  Do ilayer = 1, nwp_levels-1
     Do i = 1, nprofiles
        p1_tl = presf_tl (i,ilayer+1)
        p1 = presf (i,ilayer+1)
        p2_tl = presf_tl (i,ilayer  )
        p2 = presf (i,ilayer  )
        pm_tl = presfh_tl(i,ilayer+1)
        pm = presfh(i,ilayer+1)
        scatt_aux_tl % tbd(i,ilayer+1) = cld_profiles_tl(i) % t(ilayer+1) +    &
             & (cld_profiles_tl(i) % t(ilayer)-cld_profiles_tl(i) % t(ilayer+1)) / log(p2/p1)*log(pm/p1) + &
             & (cld_profiles(i) % t(ilayer)-cld_profiles(i) % t(ilayer+1)) / &
              & ( - log(p2/p1)*log(p2/p1) ) * (p1/p2) * (p2_tl*p1-p1_tl*p2)/(p1*p1)*log(pm/p1) + &
             & (cld_profiles(i) % t(ilayer)-cld_profiles(i) % t(ilayer+1)) / log(p2/p1) * &
              & p1/pm*(pm_tl*p1-p1_tl*pm)/(p1*p1) 
        scatt_aux % tbd(i,ilayer+1) = cld_profiles(i) % t(ilayer+1) +    &
             & (cld_profiles(i) % t(ilayer)-cld_profiles(i) % t(ilayer+1)) / &
             & log(p2/p1)*log(pm/p1) 
     Enddo
  Enddo

  !# Diagnose the horizontal clear-sky fraction

  scatt_aux_tl % clw (:,:) = 0._JPRB
  scatt_aux_tl % ciw (:,:) = 0._JPRB
  scatt_aux_tl % rain(:,:) = 0._JPRB
  scatt_aux_tl % sp  (:,:) = 0._JPRB
  scatt_aux % clw (:,:) = 0._JPRB
  scatt_aux % ciw (:,:) = 0._JPRB
  scatt_aux % rain(:,:) = 0._JPRB
  scatt_aux % sp  (:,:) = 0._JPRB

  scatt_aux_tl % ccmax(:) = 0._JPRB
  scatt_aux % ccmax(:) = 0._JPRB
  Do i = 1, nprofiles

     !# Cloud mask == layers with liquid water
     lcld(:) = (cld_profiles(i) % clw(:) > 0._JPRB)
     If (Any(lcld)) Then
        itmp = Maxloc( cld_profiles(i) % cc(:) , mask = lcld )
        scatt_aux_tl % ccmax(i) = cld_profiles_tl(i) % cc(itmp(1))
        scatt_aux % ccmax(i) = Maxval(cld_profiles(i) % cc(:), mask = lcld )
     Endif

     !# Neglect cloudiness for smallest cloud coverage
     If (scatt_aux % ccmax(i) > ccthres) Then
        scatt_aux_tl % clw (i,:) = &
          & (cld_profiles_tl(i) % clw (:) * scatt_aux % ccmax(i) - scatt_aux_tl % ccmax(i) * cld_profiles(i) % clw (:) ) / &
          & (scatt_aux % ccmax(i) * scatt_aux % ccmax(i)) 
        scatt_aux % clw (i,:) = cld_profiles(i) % clw (:) / scatt_aux % ccmax(i)
        scatt_aux_tl % ciw (i,:) = &
          & (cld_profiles_tl(i) % ciw (:) * scatt_aux % ccmax(i) - scatt_aux_tl % ccmax(i) * cld_profiles(i) % ciw (:) ) / &
          & (scatt_aux % ccmax(i) * scatt_aux % ccmax(i)) 
        scatt_aux % ciw (i,:) = cld_profiles(i) % ciw (:) / scatt_aux % ccmax(i)
        scatt_aux_tl % rain (i,:) = &
          & (cld_profiles_tl(i) % rain (:) * scatt_aux % ccmax(i) - scatt_aux_tl % ccmax(i) * cld_profiles(i) % rain (:) ) / &
          & (scatt_aux % ccmax(i) * scatt_aux % ccmax(i)) 
        scatt_aux % rain(i,:) = cld_profiles(i) % rain(:) / scatt_aux % ccmax(i)
        scatt_aux_tl % sp (i,:) = &
          & (cld_profiles_tl(i) % sp (:) * scatt_aux % ccmax(i) - scatt_aux_tl % ccmax(i) * cld_profiles(i) % sp (:) ) / &
          & (scatt_aux % ccmax(i) * scatt_aux % ccmax(i)) 
        scatt_aux % sp  (i,:) = cld_profiles(i) % sp  (:) / scatt_aux % ccmax(i)
     else
        scatt_aux_tl % clw (i,:) = 0._JPRB
        scatt_aux % clw (i,:) = 0._JPRB
        scatt_aux_tl % ciw (i,:) = 0._JPRB
        scatt_aux % ciw (i,:) = 0._JPRB
        scatt_aux_tl % rain (i,:) = 0._JPRB
        scatt_aux % rain (i,:) = 0._JPRB
        scatt_aux_tl % sp (i,:) = 0._JPRB
        scatt_aux % sp (i,:) = 0._JPRB
     Endif
  Enddo

  !# Compute nadir heights (km)
  Do ilayer = nwp_levels,1,-1
     Do i = 1, nprofiles
        p1_tl = presfh_tl(i,ilayer+1)
        p1 = presfh(i,ilayer+1)
        p2_tl = presfh_tl(i,ilayer  )
        p2 = presfh(i,ilayer  )
        If( p1 <= p2 ) then
           errorstatus(i) = errorstatus_fatal
           Write( errMessage, '( "iniscatt : problem with user-defined pressure layering")' )
           Call Rttov_ErrorReport (errorstatus(i), errMessage, NameOfRoutine)
           Stop
        End If
        scatt_aux_tl % dz(i,ilayer) = -1._JPRB *rgp /gravity /rm / 1000._JPRB &
          & *( Log(p2/p1) * cld_profiles_tl(i) % t(ilayer) + p1/p2*(p2_tl*p1 - p1_tl*p2)/(p1*p1) * cld_profiles(i) % t(ilayer) ) 
        scatt_aux % dz(i,ilayer) = -1._JPRB *rgp /gravity /rm *Log(p2/p1) * cld_profiles(i) % t(ilayer) / 1000._JPRB
     Enddo
  Enddo

  !# Interpolate optical depths (at nadir and in hPa-1) to model levels
  presi_tl(:) = 0._JPRB   !No increments on RT grid
  presi(1) = (profiles(1) % p(1) + pressure_top) / 2._JPRB
  Do ilayer = 2, nrt_levels
     presi(ilayer) = (profiles(1) % p(ilayer) + profiles(1) % p(ilayer-1)) / 2._JPRB
  Enddo
  Do i = 1, nchannels
     opdpr_tl(i,1) = transmission_tl % od_singlelayer(1,i) / (profiles(1) % p(1) - pressure_top)
     opdpr(i,1) = transmission % od_singlelayer(1,i) / (profiles(1) % p(1) - pressure_top)
     Do ilayer = 2, nrt_levels
        opdpr_tl(i,ilayer) = transmission_tl % od_singlelayer(ilayer,i) / &
             & (profiles(1) % p(ilayer) - profiles(1) % p(ilayer-1)) 
        opdpr(i,ilayer) = transmission % od_singlelayer(ilayer,i) / &
             & (profiles(1) % p(ilayer) - profiles(1) % p(ilayer-1)) 
     Enddo
  Enddo

  Do i = 1, nfrequencies
     ipf = lprofiles(i)
     Call rttov_intex_tl (nrt_levels, nwp_levels, presi_tl&
                        & , presf_tl(ipf,:), opdpr_tl(i,:), opdpm_tl(i,:)&
                        & , presi, presf(ipf,:), opdpr(i,:), opdpm(i,:)) 
  Enddo

  !# Change units
  Do ilayer = 1,nwp_levels

     !# optical depths in km-1 and at nadir
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        scatt_aux_tl % ext(i,ilayer) = &
           & opdpm_tl(i,ilayer) * (presfh(ipf,ilayer+1) - presfh(ipf,ilayer)) &
             & / scatt_aux % dz(ipf,ilayer) * angles(ipf) % coszen &
         & + opdpm(i,ilayer) * (presfh_tl(ipf,ilayer+1) - presfh_tl(ipf,ilayer)) &
             & / scatt_aux % dz(ipf,ilayer) * angles(ipf) % coszen &
         & - opdpm(i,ilayer) * (presfh(ipf,ilayer+1) - presfh(ipf,ilayer)) &
             & * scatt_aux_tl % dz(ipf,ilayer) / (scatt_aux % dz(ipf,ilayer) * scatt_aux % dz(ipf,ilayer)) * angles(ipf) % coszen 
        scatt_aux % ext(i,ilayer) = opdpm(i,ilayer) &
             & * (presfh(ipf,ilayer+1) - presfh(ipf,ilayer)) &
             & / scatt_aux % dz(ipf,ilayer) * angles(ipf) % coszen 
        !# remove null o.d.
        If ( scatt_aux % ext(i,ilayer) < 1.e-10_JPRB) Then
          scatt_aux_tl % ext(i,ilayer) = 0._JPRB
          scatt_aux % ext(i,ilayer) = 1.e-10_JPRB
        Endif
     Enddo
     !# condensate from g/g to g.m-3
     Do i = 1, nprofiles
        scatt_aux_tl % clw(i,ilayer) = &
             & rm / rgp * 100000._JPRB * ( &
               & scatt_aux_tl % clw(i,ilayer) * presf(i,ilayer) / cld_profiles(i) % t(ilayer) &
              & +scatt_aux % clw(i,ilayer) * presf_tl(i,ilayer) / cld_profiles(i) % t(ilayer) &
              & -scatt_aux % clw(i,ilayer) * presf(i,ilayer) &
                 & * cld_profiles_tl(i) % t(ilayer) / ( cld_profiles(i) % t(ilayer)*cld_profiles(i) % t(ilayer)) &
                                  & ) 
        scatt_aux % clw(i,ilayer) = scatt_aux % clw(i,ilayer) * presf(i,ilayer) * 100._JPRB * &
             & rm / rgp / cld_profiles(i) % t(ilayer) * 1000._JPRB 
        scatt_aux_tl % ciw(i,ilayer) = &
             & rm / rgp * 100000._JPRB * ( &
               & scatt_aux_tl % ciw(i,ilayer) * presf(i,ilayer) / cld_profiles(i) % t(ilayer) &
              & +scatt_aux % ciw(i,ilayer) * presf_tl(i,ilayer) / cld_profiles(i) % t(ilayer) &
              & -scatt_aux % ciw(i,ilayer) * presf(i,ilayer) &
                 & * cld_profiles_tl(i) % t(ilayer) / ( cld_profiles(i) % t(ilayer)*cld_profiles(i) % t(ilayer)) &
                                  & ) 
        scatt_aux % ciw(i,ilayer) = scatt_aux % ciw(i,ilayer) * presf(i,ilayer) * 100._JPRB * &
             & rm / rgp / cld_profiles(i) % t(ilayer) * 1000._JPRB 
     Enddo
     !# rates from kg/(m2.s) to mm.s-1
     scatt_aux_tl % rain(:,ilayer) = scatt_aux_tl % rain(:,ilayer) / rho_rain
     scatt_aux % rain(:,ilayer) = scatt_aux % rain(:,ilayer) / rho_rain
     scatt_aux_tl % sp(:,ilayer) = scatt_aux_tl % sp(:,ilayer) / rho_snow
     scatt_aux % sp  (:,ilayer) = scatt_aux % sp  (:,ilayer) / rho_snow

     !# rates from mm.s-1 to mm.h-1
     scatt_aux_tl % rain(:,ilayer) = scatt_aux_tl % rain(:,ilayer) * 3600._JPRB 
     scatt_aux % rain(:,ilayer) = scatt_aux % rain(:,ilayer) * 3600._JPRB 
     scatt_aux_tl % sp  (:,ilayer) = scatt_aux_tl % sp  (:,ilayer) * 3600._JPRB
     scatt_aux % sp  (:,ilayer) = scatt_aux % sp  (:,ilayer) * 3600._JPRB

     !# rates (mm.h-1) to water content (g.m-3)
     !# fit to cloud model
     Where ( scatt_aux % rain(:,ilayer) > 0.0_JPRB) &
       & scatt_aux_tl % rain(:,ilayer) = scatt_aux_tl % rain(:,ilayer) &
          & * (coef_scatt%conv_rain(2)) * (scatt_aux %rain(:,ilayer)**(coef_scatt%conv_rain(2)-1._JPRB)) * &
     & (coef_scatt%conv_rain(1))**(coef_scatt%conv_rain(2)) 
     scatt_aux % rain(:,ilayer) = (scatt_aux % rain(:,ilayer) * coef_scatt%conv_rain(1))**(coef_scatt%conv_rain(2)) 
     Where ( scatt_aux % sp(:,ilayer) > 0.0_JPRB) &
       & scatt_aux_tl % sp(:,ilayer) = scatt_aux_tl % sp(:,ilayer) &
          & * (coef_scatt%conv_sp(2)) * (scatt_aux % sp(:,ilayer)**(coef_scatt%conv_sp(2)-1._JPRB)) * &
     & (coef_scatt%conv_sp(1))**(coef_scatt%conv_sp(2)) 
     scatt_aux % sp  (:,ilayer) = (scatt_aux % sp  (:,ilayer) * coef_scatt%conv_sp(1))**(coef_scatt%conv_sp(2))
  Enddo

  !# Cloud/rain absorption/scattering parameters
  Call rttov_mieproc_tl (&
       & nprofiles,         &! in
       & nfrequencies,      &! in
       & nchannels,         &! in
       & lprofiles,         &! in
       & channels,          &! in
       & nwp_levels,        &! in
       & cld_profiles,      &! in
       & cld_profiles_tl,   &! in
       & coef_rttov,        &! in
       & coef_scatt,        &! in
       & scatt_aux,         &! inout
       & scatt_aux_tl,      &! inout
       & cld_radiance)       ! inout 

  !# Scattering parameters for eddington calculation
  Call rttov_iniedd_tl(  &
       & nwp_levels,    &! in
       & nprofiles ,    &! in
       & nfrequencies,  &! in
       & nchannels ,    &! in
       & lprofiles ,    &! in
       & coef_scatt,    &! in
       & angles    ,    &! in
       & scatt_aux ,    &! inout
       & scatt_aux_tl)   ! inout 
  !
  !# Emissivities
  !

  !# Compute surface emissivity using total od
  zod_up_cld_tl(:) = 0._JPRB
  zod_up_cld(:) = 0._JPRB
  Do ilayer = 1, nwp_levels
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        zod_up_cld_tl(i) = zod_up_cld_tl(i) + &
             & ( scatt_aux_tl % ext(i,ilayer) * scatt_aux % dz(ipf,ilayer) &
              & +scatt_aux % ext(i,ilayer) * scatt_aux_tl % dz(ipf,ilayer)) / angles(ipf) % coszen 
        zod_up_cld(i) = zod_up_cld(i) + &
             & scatt_aux % ext(i,ilayer) * scatt_aux % dz(ipf,ilayer) / angles(ipf) % coszen 
     Enddo
  Enddo
  transmissioncld % tau_surf(:) = Exp(-zod_up_cld(:))
  transmissioncld_tl % tau_surf(:) = -zod_up_cld_tl(:) * transmissioncld % tau_surf(:)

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
       & transmissioncld,      &! in
       & calcemiss,            &! in
       & scatt_aux % ems_cld,  &! inout
       & scatt_aux % ref_cld,  &! out
       & errorstatus          ) ! inout 
  scatt_aux_tl % ems_cld(:) = 0._JPRB
  Call rttov_calcemis_mw_tl( &
       & profiles,             &! in
       & profiles_tl,          &! in
       & angles,               &! in
       & coef_rttov,           &! in
       & nfrequencies,         &! in
       & nchannels,            &! in
       & nprofiles,            &! in
       & channels,             &! in
       & polarisations,        &! in
       & lprofiles,            &! in
       & transmissioncld,      &! in
       & transmissioncld_tl,   &! in
       & calcemiss,            &! in
       & scatt_aux_tl % ems_cld,  &! inout
       & scatt_aux_tl % ref_cld)   ! out 

  !# Compute the emissivity over pi for boundary conditions
  scatt_aux_tl % ems_bnd(:) = 0._JPRB
  scatt_aux % ems_bnd(:) = 0._JPRB
  Do iangle = 1, nangle_scatt /2 - 3
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        transmissioncld % tau_surf(i) = Exp(-zod_up_cld(i) * angles(ipf) % coszen / mue_scatt(iangle))
        transmissioncld_tl % tau_surf(i) = - zod_up_cld_tl(i) * angles(ipf) % coszen / mue_scatt(iangle) &
                                             & * transmissioncld % tau_surf(i) 
     Enddo
     prof_bnd % zenangle = Acos( mue_scatt(iangle) ) / deg2rad
     Call rttov_setgeometry( &
          & prof_bnd,          &! in
          & coef_rttov,        &! in
          & angles_bnd(1) )     ! out 
     If (nprofiles > 1)  angles_bnd(2:nprofiles) = angles_bnd(1)

     Call rttov_calcemis_mw( &
          & profiles,             &! in
          & angles_bnd,           &! in
          & coef_rttov,           &! in
          & nfrequencies,         &! in
          & nchannels,            &! in
          & nprofiles,            &! in
          & channels,             &! in
          & polarisations,        &! in
          & lprofiles,            &! in
          & transmissioncld,      &! in
          & calcemiss,            &! in
          & emissivity,           &! inout
          & reflectivity,         &! out
          & errorstatus          ) ! inout 
     emissivity_tl(:) = 0._JPRB
     Call rttov_calcemis_mw_tl( &
          & profiles,             &! in
          & profiles_tl,          &! in
          & angles_bnd,           &! in
          & coef_rttov,           &! in
          & nfrequencies,         &! in
          & nchannels,            &! in
          & nprofiles,            &! in
          & channels,             &! in
          & polarisations,        &! in
          & lprofiles,            &! in
          & transmissioncld,      &! in
          & transmissioncld_tl,   &! in
          & calcemiss,            &! in
          & emissivity_tl,        &! inout
          & reflectivity_tl)     ! out 

     scatt_aux_tl % ems_bnd(:) = scatt_aux_tl % ems_bnd(:) + &
             & 2._JPRB * emissivity_tl(:) * weight_scatt(iangle) * mue_scatt(iangle) 
     scatt_aux % ems_bnd(:) = scatt_aux % ems_bnd(:) + &
             & 2._JPRB * emissivity(:) * weight_scatt(iangle) * mue_scatt(iangle) 
  Enddo

  !# Validity domain of fastem v2 for angle < 64 deg
  Do iangle = nangle_scatt /2 - 2, nangle_scatt /2
     scatt_aux_tl % ems_bnd(:) = scatt_aux_tl % ems_bnd(:) + &
             & emissivity_tl(:) * weight_scatt(iangle) * mue_scatt(iangle) 
     scatt_aux % ems_bnd(:) = scatt_aux % ems_bnd(:) + &
             & emissivity(:) * weight_scatt(iangle) * mue_scatt(iangle) 
  Enddo

  !# Compute the reflectivity over pi >> for boundary conditions
  scatt_aux_tl % ref_bnd(:) = - scatt_aux_tl % ems_bnd(:)
  scatt_aux % ref_bnd(:) = 1._JPRB - scatt_aux % ems_bnd(:)

  !# Deallocate
  alloc_status(:) = 0
  Deallocate( transmissioncld    % tau_surf ,stat= alloc_status(1))
  Deallocate( transmissioncld_tl % tau_surf ,stat= alloc_status(2))
  If( any(alloc_status /= 0) ) then
     errorstatus(1) = errorstatus_fatal
     Write( errMessage, '( "mem deallocation error")' )
     Call Rttov_ErrorReport (errorstatus(1), errMessage, NameOfRoutine)
     Stop
  End If
IF (LHOOK) CALL DR_HOOK('RTTOV_INISCATT_TL',1,ZHOOK_HANDLE)

End Subroutine rttov_iniscatt_tl
