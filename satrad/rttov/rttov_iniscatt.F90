!
Subroutine rttov_iniscatt (&
      & nfrequencies,      &! in
      & nprofiles,         &! in
      & nchannels,         &! in
      & channels,          &! in
      & polarisations,     &! in
      & lprofiles,         &! in
      & profiles,          &! in  
      & cld_profiles,      &! in 
      & coef_rttov,        &! in
      & coef_scatt,        &! in
      & transmission,      &! in
      & angles,            &! out
      & scatt_aux,         &! inout
      & cld_radiance )      ! inout 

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
  Integer(Kind=jpim),                  Intent(in)    :: nchannels               ! Number of output radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),  Intent(in)    :: nfrequencies
  Integer(Kind=jpim),  Intent(in)    :: channels(nfrequencies)
  Integer(Kind=jpim),  Intent(in)    :: polarisations(nchannels,3)
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)    ! Profiles indices
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)     ! Atmospheric profiles
  Type(rttov_coef),         Intent(in)    :: coef_rttov              ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt              ! RTTOV_SCATT Coefficients
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles) ! Cloud profiles on NWP levels
  Type(transmission_Type),  Intent(in)    :: transmission            ! transmittances and od
  Type(geometry_Type),      Intent(out)   :: angles(nprofiles)       ! angles
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux               ! auxiliary profile variables
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance            ! radiances

  !local variables:
  Integer(Kind=jpim)            :: nwp_levels 
  Integer(Kind=jpim)            :: nrt_levels 
  Integer(Kind=jpim)            :: ilayer, i, ipf, iangle
  Integer(Kind=jpim)            :: errorstatus(nprofiles)  ! return flag
  Real(Kind=jprb)               :: p1, p2, pm
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1) % nlevels ) :: presf      ! pressure levels [hPa]
  Real(Kind=jprb), Dimension( nprofiles, cld_profiles(1)%nlevels +1) :: presfh     ! half-level NWP pressure levels [hPa]
  Real(Kind=jprb), Dimension( profiles(1) % nlevels )                :: presi      ! half-level RTTOV pressure levels [hPa]
  Real(Kind=jprb), Dimension( nchannels, cld_profiles(1) % nlevels ) :: opdpm
  Real(Kind=jprb), Dimension( nchannels, profiles(1) % nlevels )     :: opdpr
  Real(Kind=jprb), Dimension( nchannels )                            :: zod_up_cld ! opt. depth from top of the atmosphere 
  ! (with clouds)
  Real(Kind=jprb), Dimension( nchannels )                            :: emissivity   ! surface emissivity
  Real(Kind=jprb), Dimension( nchannels )                            :: reflectivity ! surface reflectivity
  Integer(Kind=jpim), Dimension(10)                                  :: alloc_status
  Logical, Dimension( nchannels )                         :: calcemiss
  Logical, Dimension( cld_profiles(1) % nlevels )         :: lcld
  Type(transmission_Type)                                 :: transmissioncld       ! for transmittances with cloud
  Type(profile_Type)                                      :: prof_bnd              ! profile (for zenith angle only)
  Type(geometry_Type)                                     :: angles_bnd(nprofiles) ! angles
  Character (len=80) :: errMessage
  Character (len=15) :: NameOfRoutine = 'rttov_iniscatt '
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !
  !# Initialise
  !

IF (LHOOK) CALL DR_HOOK('RTTOV_INISCATT',0,ZHOOK_HANDLE)
  nwp_levels = cld_profiles(1) % nlevels   
  nrt_levels = profiles(1) % nlevels

  alloc_status(:) = 0
  Allocate( transmissioncld % tau_surf ( nchannels ) ,stat= alloc_status(1))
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
     presf(i,:)  = Max( cld_profiles(i) % p (:), pressure_top)
     presfh(i,:) = Max( cld_profiles(i) % ph(:), pressure_top)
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
     If (Any(lcld)) scatt_aux % ccmax(i) = Maxval(cld_profiles(i) % cc(:), mask = lcld )

     !# Neglect cloudiness for smallest cloud coverage
     If (scatt_aux % ccmax(i) > ccthres) Then
        scatt_aux % clw (i,:) = cld_profiles(i) % clw (:) / scatt_aux % ccmax(i)
        scatt_aux % ciw (i,:) = cld_profiles(i) % ciw (:) / scatt_aux % ccmax(i)
        scatt_aux % rain(i,:) = cld_profiles(i) % rain(:) / scatt_aux % ccmax(i)
        scatt_aux % sp  (i,:) = cld_profiles(i) % sp  (:) / scatt_aux % ccmax(i)
     else
        scatt_aux % clw (i,:) = 0._JPRB
        scatt_aux % ciw (i,:) = 0._JPRB
        scatt_aux % rain(i,:) = 0._JPRB
        scatt_aux % sp  (i,:) = 0._JPRB
     Endif
  Enddo

  !# Compute nadir heights (km)
  Do ilayer = nwp_levels,1,-1
     Do i = 1, nprofiles
        p1 = presfh(i,ilayer+1)
        p2 = presfh(i,ilayer  )
        If( p1 <= p2 ) then
           errorstatus(i) = errorstatus_fatal
           Write( errMessage, '( "iniscatt : problem with user-defined pressure layering")' )
           Call Rttov_ErrorReport (errorstatus(i), errMessage, NameOfRoutine)
           Stop
        End If
        scatt_aux % dz(i,ilayer) = -1._JPRB *rgp /gravity /rm *Log(p2/p1) * cld_profiles(i) % t(ilayer) / 1000._JPRB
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
        scatt_aux % ext(i,ilayer) = Max ( scatt_aux % ext(i,ilayer), 1.e-10_JPRB)
     Enddo
     !# condensate from g/g to g.m-3
     Do i = 1, nprofiles
        scatt_aux % clw(i,ilayer) = scatt_aux % clw(i,ilayer) * presf(i,ilayer) * 100._JPRB * &
             & rm / rgp / cld_profiles(i) % t(ilayer) * 1000._JPRB 
        scatt_aux % ciw(i,ilayer) = scatt_aux % ciw(i,ilayer) * presf(i,ilayer) * 100._JPRB * &
             & rm / rgp / cld_profiles(i) % t(ilayer) * 1000._JPRB 
     Enddo
     !# rates from kg/(m2.s) to mm.s-1
     !# Note that for solid precipitation, 
     !#   the rate is defined with respect to solid precipitation and not to equivalent water
     scatt_aux % rain(:,ilayer) = scatt_aux % rain(:,ilayer) / rho_rain
     scatt_aux % sp  (:,ilayer) = scatt_aux % sp  (:,ilayer) / rho_snow

     !# rates from mm.s-1 to mm.h-1
     scatt_aux % rain(:,ilayer) = scatt_aux % rain(:,ilayer) * 3600._JPRB 
     scatt_aux % sp  (:,ilayer) = scatt_aux % sp  (:,ilayer) * 3600._JPRB

     !# rates (mm.h-1) to water content (g.m-3)
     !# fit to cloud model
     scatt_aux % rain(:,ilayer) = (scatt_aux % rain(:,ilayer) * coef_scatt%conv_rain(1))**(coef_scatt%conv_rain(2)) 
     scatt_aux % sp  (:,ilayer) = (scatt_aux % sp  (:,ilayer) * coef_scatt%conv_sp(1))**(coef_scatt%conv_sp(2))
  Enddo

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
  transmissioncld % tau_surf(:) = Exp(-zod_up_cld(:))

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

  !# Compute the emissivity over pi for boundary conditions
  scatt_aux % ems_bnd(:) = 0._JPRB
  Do iangle = 1, nangle_scatt /2 - 3
     Do i = 1, nfrequencies
        ipf = lprofiles(i)
        transmissioncld % tau_surf(i) = Exp(-zod_up_cld(i) * (angles(ipf) % coszen / mue_scatt(iangle)))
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

  !# Deallocate
  alloc_status(:) = 0
  Deallocate( transmissioncld    % tau_surf ,stat= alloc_status(1))
  If( any(alloc_status /= 0) ) then
     errorstatus(1) = errorstatus_fatal
     Write( errMessage, '( "mem deallocation error")' )
     Call Rttov_ErrorReport (errorstatus(1), errMessage, NameOfRoutine)
     Stop
  End If
IF (LHOOK) CALL DR_HOOK('RTTOV_INISCATT',1,ZHOOK_HANDLE)

End Subroutine rttov_iniscatt
