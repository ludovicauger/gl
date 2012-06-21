Subroutine rttov_integrate_polar_k( &
     & addcosmic,     &! in
     & switchrad,     &! in
     & nchannels,     &! in
     & nprofiles,     &! in
     & angles,        &! in
     & channels,      &! in
     & lprofiles,     &! in
     & emissivity,    &! in
     & emissivity_k,     &! inout
     & reflectivity,     &! in
     & reflectivity_k,   &! inout
     & transmission,     &! in
     & transmission_k,   &! inout
     & profiles,         &! in
     & profiles_k,       &! inout
     & aux_prof,         &! in
     & aux_prof_k,       &! inout
     & coef,             &! in
     & rad ,             &! in
     & auxrad ,          &! in
     & auxrad_stream,    &! in
     & auxrad_stream_k,  &! in
     & rad_k           )  ! inout 
  !
  ! Description:
  ! To perform K integration of radiative transfer equation
  ! in rttov suite, calculating radiances and brightness temperature
  ! for polarimetric radiometers e.g. Windsat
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
  !    Copyright 2007, EUMETSAT, All Rights Reserved.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0    04/06/07   Original code.  R. Saunders
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:

  Use rttov_const, only :   &
       & sensor_id_po      ,&
       & sensor_id_mw      ,&
       & min_tau       

  Use rttov_types, Only : &
       & geometry_Type  ,&
       & rttov_coef     ,&
       & profile_Type   ,&
       & profile_aux    ,&
       & transmission_Type  ,&
       & radiance_Type  ,&
       & radiance_aux
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Logical,                 Intent(in)    :: addcosmic
  Logical,                 Intent(in)    :: switchrad  ! true if input is BT
  Integer(Kind=jpim),      Intent(in)    :: nchannels
  Integer(Kind=jpim),      Intent(in)    :: nprofiles
  Integer(Kind=jpim),      Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),      Intent(in)    :: lprofiles(nchannels)
  Real(Kind=jprb),         Intent(in)    :: emissivity(nchannels)
  Real(Kind=jprb),         Intent(in)    :: reflectivity(nchannels)
  Type(geometry_Type),     Intent(in)    :: angles(nprofiles)  ! geometry angles
  Type(rttov_coef),        Intent(in)    :: coef
  Type(profile_Type),      Intent(in) ,Target   :: profiles(nprofiles)
  Type(profile_aux) ,      Intent(in) ,Target   :: aux_prof(nprofiles)
  Type(transmission_Type), Intent(in):: transmission
  Type(radiance_Type),     Intent(in)    :: rad
  Type(radiance_aux),      Intent(in)    :: auxrad
  Real(Kind=jprb),         Intent(inout) :: emissivity_k(nchannels)
  Real(Kind=jprb),         Intent(inout) :: reflectivity_k(nchannels)
  Type(profile_Type),      Intent(inout) ,Target   :: profiles_k(nchannels)
  Type(profile_aux) ,      Intent(inout) ,Target   :: aux_prof_k(nchannels)
  Type(transmission_Type), Intent(inout) :: transmission_k
  Type(radiance_Type),     Intent(inout) :: rad_k
  Type(radiance_aux),      Intent(inout) :: auxrad_stream
  Type(radiance_aux),      Intent(inout) :: auxrad_stream_k

!INTF

#include "rttov_calcbt_ad.h"
#include "rttov_calcrad_k.h"


  !local variables:
  Real(Kind=jprb) :: cfraction(nchannels)
  Real(Kind=jprb) :: cfraction_k(nchannels)

  Real(Kind=jprb) :: rad_tmp
  Real(Kind=jprb) :: meanrad_up(nchannels)
  Real(Kind=jprb) :: meanrad_up_2d(nchannels, profiles(1) % nlevels)
  Real(Kind=jprb) :: meanrad_down(nchannels)

  Real(Kind=jprb) :: rad_layer_k(profiles(1) % nlevels,nchannels)
  Real(Kind=jprb) :: rad_surfair_k(nchannels)
  Real(Kind=jprb) :: rad_skin_k(nchannels)
  Real(Kind=jprb) :: rad_up_k(profiles(1) % nlevels, nchannels)
  Real(Kind=jprb) :: rad_down_k(profiles(1) % nlevels, nchannels)
  Real(Kind=jprb) :: rad_down_cloud_k(profiles(1) % nlevels, nchannels)
  Real(Kind=jprb) :: rad_tmp_k(nchannels)
  Real(Kind=jprb) :: rad_tmp_k_2d(nchannels, profiles(1) % nlevels)
  Real(Kind=jprb) :: meanrad_up_k(nchannels)
  Real(Kind=jprb) :: meanrad_up_k_2d(nchannels, profiles(1) % nlevels)
  Real(Kind=jprb) :: meanrad_down_k(nchannels)
  Real(Kind=jprb) :: tau_prod
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  Integer(Kind=jpim) :: i,j,lev

  Type(profile_aux),   Pointer   :: aux
  Type(profile_aux),   Pointer   :: aux_k

  !- End of header --------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_POLAR_K',0,ZHOOK_HANDLE)
  !----------------------------------------------------------------------------

  !----------------------------
  !7. calculate layer radiances
  !----------------------------

! if input K unit is temperature, convert it in radiance
! call AD routine because all arguments size are nchannels
  if ( switchrad )  then
     Call rttov_calcbt_ad( &
          & nchannels,     &! in
          & channels,      &! in
          & coef,          &! in
          & rad,           &! in
          & rad_k     )     ! inout   output is only rad_k%total
  endif

  ! initialisation of local variables
  rad_layer_k(:,:) = 0._JPRB
  rad_surfair_k(:) = 0._JPRB
  rad_skin_k(:)    = 0._JPRB
  rad_up_k(:,:)         = 0._JPRB
  rad_down_k(:,:)       = 0._JPRB
  rad_down_cloud_k(:,:) = 0._JPRB

  Do i = 1, nchannels
     cfraction(i) = aux_prof( lprofiles(i) )%cfraction
  End Do

  !---------------------------
  !6. calculate total radiance
  !---------------------------

  rad_k%clear(:)  = (1 - cfraction(:)) * rad_k%total(:)
  rad_k%cloudy(:) = cfraction(:) * rad_k%total(:)
  cfraction_k(:)  = ( rad%cloudy(:) - rad%clear(:) ) * rad_k%total(:)

  Do i = 1, nchannels
     aux_prof_k( i )%cfraction =&
           & aux_prof_k( i )%cfraction + cfraction_k(i)
  End Do

 
  !---------------
  !5.1 Upward part
  !---------------
  rad_up_k(:,:)    = rad_up_k(:,:)    + rad_k % overcast(:,:)
  rad_layer_k(:,:) = rad_layer_k(:,:) + rad_k % overcast(:,:) * transmission % tau_layer(:,:,1)
  transmission_k% tau_layer(:,:,1) = transmission_k% tau_layer(:,:,1) + rad_k % overcast(:,:) * auxrad%layer(:,:)
  rad_k % overcast(:,:) = 0._JPRB

  !--------------------------------
  !4. cosmic temperature correction
  !--------------------------------

  !calculate planck function corresponding to tcosmic=2.7k
  !deblonde tcosmic for microwave sensors only

  If ( addcosmic ) Then
     reflectivity_k(:) = reflectivity_k(:) + rad_k % clear(:) *&
            & auxrad%cosmic(:) * transmission % tau_surf(:,1) * transmission % tau_surf(:,1)
     transmission_k% tau_surf(:,1) = transmission_k% tau_surf(:,1) + rad_k % clear(:) *&
           & 2 * reflectivity(:) * auxrad%cosmic(:) * transmission % tau_surf(:,1)
  Endif

  !-----------------------
  !3. surface contribution
  !-----------------------
  emissivity_k(:)  = emissivity_k(:) + rad_k % clear(:) *&
        & auxrad%skin(:) * transmission % tau_surf(:,1)
  transmission_k% tau_surf(:,1)    = transmission_k% tau_surf(:,1)   + rad_k % clear(:) *&
        & auxrad%skin(:) * emissivity(:)
  rad_skin_k(:)    = rad_skin_k(:)   + rad_k % clear(:) *&
        & emissivity(:) * transmission % tau_surf(:,1)

  emissivity_k(:)  = emissivity_k(:) + rad_k % upclear(:) *&
        & auxrad%skin(:) * transmission % tau_surf(:,1)
  transmission_k% tau_surf(:,1)    = transmission_k% tau_surf(:,1)   + rad_k % upclear(:) *&
        & auxrad%skin(:) * emissivity(:)
  rad_skin_k(:)    = rad_skin_k(:)   + rad_k % upclear(:) *&
        & emissivity(:) * transmission % tau_surf(:,1)


  Do i = 1, nchannels
     aux     => aux_prof(  lprofiles(i) )
     aux_k   => aux_prof_k( i )
     rad_tmp_k(i)        = 0._JPRB

     !2.3 near-surface layer
     !----------------------
     ! add upward and downward parts
     lev = aux % nearestlev_surf - 1
     If ( aux % pfraction_surf < 0.0_JPRB ) lev = lev + 1

     ! repeat direct code
     meanrad_up(i) = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) ) * &
           & ( transmission % tau_layer(lev,i,1) - transmission % tau_surf(i,1) )

     If ( transmission % tau_surf(i,1) > min_tau ) Then
        rad_tmp = meanrad_up(i) / ( transmission % tau_layer(lev,i,1) * transmission % tau_surf(i,1) )
     Else
        rad_tmp    = 0.0_JPRB
     End If
     meanrad_down(i) = auxrad%down(lev,i,1) + rad_tmp
  end do

  Do i = 1, nchannels
     aux     => aux_prof(    lprofiles(i) )

     !2.3 near-surface layer
     !----------------------
     ! add upward and downward parts
     lev = aux % nearestlev_surf - 1
     If ( aux % pfraction_surf < 0.0_JPRB ) lev = lev + 1

     meanrad_up_k(i)     = 0._JPRB
     meanrad_down_k(i)   = 0._JPRB
     meanrad_up_k(i) = rad_up_k(aux % nearestlev_surf,i)
     rad_up_k(aux % nearestlev_surf,i) = 0._JPRB
     meanrad_down_k(i)  =   rad_k % reflclear(i) *&
           & transmission % tau_surf(i,1) *  transmission % tau_surf(i,1) * reflectivity(i)
     transmission_k% tau_surf(i,1) = transmission_k% tau_surf(i,1) + rad_k % reflclear(i) *&
           & 2._JPRB * transmission % tau_surf(i,1) * reflectivity(i) * meanrad_down(i)
     reflectivity_k(i) = reflectivity_k(i) + rad_k % reflclear(i) *&
           & transmission % tau_surf(i,1) * transmission % tau_surf(i,1) * meanrad_down(i)
     rad_k % reflclear(i) = 0._JPRB

     meanrad_up_k(i) = meanrad_up_k(i) + rad_k % upclear(i)
     rad_k % upclear(i) = 0._JPRB

     meanrad_up_k(i)      = meanrad_up_k(i)      + rad_k % clear(i)
     meanrad_down_k(i)    = meanrad_down_k(i)    + rad_k % clear(i) *&
           & transmission % tau_surf(i,1) * transmission % tau_surf(i,1) * reflectivity(i)
     transmission_k% tau_surf(i,1) = transmission_k% tau_surf(i,1) + rad_k % clear(i) *&
            & 2._JPRB * transmission % tau_surf(i,1) * reflectivity(i) * meanrad_down(i)
     reflectivity_k(i) = reflectivity_k(i) + rad_k % clear(i) *&
            & transmission % tau_surf(i,1) * transmission % tau_surf(i,1) * meanrad_down(i)
     rad_k % clear(i)  = 0._JPRB

     ! assume that there is no atmospheric source term for 3rd or 4th Stokes vector elements
  !   if (kpol >= 3) meanrad_up_k(i) = 0.0

     !meanrad_up_k(i)    = meanrad_up_k(i)
     rad_up_k(lev,i) = rad_up_k(lev,i) + meanrad_up_k(i)

     rad_down_k(lev,i) = meanrad_down_k(i)
     rad_tmp_k(i)         = rad_tmp_k(i) + meanrad_down_k(i)
     meanrad_down_k(i)    = 0._JPRB

     ! on peut creer une variable intermediaire pour gagner
     ! du temps rad_tmp_k * meanrad_up / (tau_prod*tau_prod)
     If ( transmission % tau_surf(i,1) > min_tau ) Then
        tau_prod = transmission % tau_layer(lev,i,1) * transmission % tau_surf(i,1)
        meanrad_up_k(i) = meanrad_up_k(i) + rad_tmp_k(i) /&
              & tau_prod
        transmission_k% tau_layer(lev,i,1) = transmission_k% tau_layer(lev,i,1) - rad_tmp_k(i) *&
              & meanrad_up(i) *  transmission % tau_surf(i,1) / (tau_prod*tau_prod)
        transmission_k% tau_surf(i,1) = transmission_k% tau_surf(i,1) - rad_tmp_k(i) *&
              & meanrad_up(i) * transmission % tau_layer(lev,i,1) / (tau_prod*tau_prod)
        rad_tmp_k(i) = 0.0_JPRB
     Else
        rad_tmp_k(i) = 0.0_JPRB
     End If

     ! on peut creer une variable intermediaire pour gagner
     ! du temps 0.5 * meanrad_up_k * ( auxrad%surfair(i) + auxrad%layer(lev,i)
     ! rad_surfair_k(i) est certainement inutile car plus utilise
     rad_surfair_k(i)   = rad_surfair_k(i)   + 0.5_JPRB * meanrad_up_k(i) *&
            & ( transmission % tau_layer(lev,i,1) - transmission % tau_surf(i,1) )
     rad_layer_k(lev,i) = rad_layer_k(lev,i) + 0.5_JPRB * meanrad_up_k(i) *&
            & ( transmission % tau_layer(lev,i,1) - transmission % tau_surf(i,1) )
     transmission_k% tau_layer(lev,i,1) = transmission_k% tau_layer(lev,i,1) + 0.5_JPRB * meanrad_up_k(i) *&
            & ( auxrad%surfair(i) + auxrad%layer(lev,i) )
     transmission_k% tau_surf(i,1) = transmission_k% tau_surf(i,1) - 0.5_JPRB * meanrad_up_k(i) * &
            & ( auxrad%surfair(i) + auxrad%layer(lev,i) )
     meanrad_up_k(i) = 0._JPRB
    End Do

    rad_tmp_k_2d(:,:) = 0._JPRB
    meanrad_up_k_2d(:,:) = 0._JPRB

     !2.2 layers between standard pressure levels
     !-------------------------------------------

  Do i = 1, nchannels
     aux     => aux_prof(    lprofiles(i) )

     !2.2 layers between standard pressure levels
     !-------------------------------------------
     Do lev = profiles(1) % nlevels, 2, -1

        ! direct code
        meanrad_up_2d(i,lev) = 0.5_JPRB * ( auxrad%layer(lev,i)   + auxrad%layer(lev-1,i) ) * &
                & ( transmission % tau_layer(lev-1,i,1) - transmission % tau_layer(lev,i,1) )

        rad_tmp_k_2d(i,lev)           = rad_tmp_k_2d(i,lev)           + rad_down_k(lev,i)
        rad_down_k(lev-1,i) = rad_down_k(lev-1,i) + rad_down_k(lev,i)

        If ( transmission % tau_layer(lev,i,1) > min_tau ) Then
           ! on peut creer une variable intermediaire pour gagner
           ! du temps rad_tmp_k * meanrad_up / (tau_prod*tau_prod)
           tau_prod = transmission % tau_layer(lev,i,1) * transmission % tau_layer(lev-1,i,1)
           meanrad_up_k_2d(i,lev)         = meanrad_up_k_2d(i,lev)         + rad_tmp_k_2d(i,lev) /&
                 & tau_prod
           transmission_k % tau_layer(lev,i,1) = transmission_k % tau_layer(lev,i,1)- rad_tmp_k_2d(i,lev) *&
                 & transmission % tau_layer(lev-1,i,1)* meanrad_up_2d(i,lev) / (tau_prod*tau_prod)
           transmission_k % tau_layer(lev-1,i,1) = transmission_k % tau_layer(lev-1,i,1)-rad_tmp_k_2d(i,lev)*&
                 & transmission % tau_layer(lev,i,1)*meanrad_up_2d(i,lev) / (tau_prod*tau_prod)
           rad_tmp_k_2d(i,lev) = 0._JPRB
        Else
           rad_tmp_k_2d(i,lev) = 0._JPRB
        End If

        meanrad_up_k_2d(i,lev)      = meanrad_up_k_2d(i,lev)      + rad_up_k(lev,i)
        rad_up_k(lev-1,i) = rad_up_k(lev-1,i) + rad_up_k(lev,i)
        rad_layer_k(lev,i)   = rad_layer_k(lev,i)   + meanrad_up_k_2d(i,lev) *&
              & 0.5_JPRB * ( transmission % tau_layer(lev-1,i,1)-transmission % tau_layer(lev,i,1))
        rad_layer_k(lev-1,i) = rad_layer_k(lev-1,i) + meanrad_up_k_2d(i,lev) *&
              & 0.5_JPRB * ( transmission % tau_layer(lev-1,i,1) - transmission % tau_layer(lev,i,1))
        transmission_k % tau_layer(lev-1,i,1) = transmission_k % tau_layer(lev-1,i,1)+ meanrad_up_k_2d(i,lev) *&
              & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) )
        transmission_k % tau_layer(lev,i,1) = transmission_k % tau_layer(lev,i,1) - meanrad_up_k_2d(i,lev) *&
              & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) )
     End Do
  End Do

  !2.1 layer above top pressure level
  !----------------------------------
  !
  rad_up_k(1,:)    = rad_up_k(1,:)      + rad_down_k(1,:) /&
        & transmission % tau_layer(1,:,1)
  transmission_k% tau_layer(1,:,1) = transmission_k% tau_layer(1,:,1)   - rad_down_k(1,:) *&
        & auxrad%down(1,:,1) / transmission % tau_layer(1,:,1)
  rad_down_k(1,:)  = 0._JPRB

  rad_layer_k(1,:) = rad_layer_k(1,:) + rad_up_k(1,:) *&
        & ( 1.0_JPRB-transmission % tau_layer(1,:,1) )
  transmission_k% tau_layer(1,:,1) = transmission_k% tau_layer(1,:,1) - rad_up_k(1,:) *&
         & auxrad%layer(1,:)
  rad_up_k(1,:)    = 0._JPRB

  Call rttov_calcrad_k( &
     & nchannels,       &! in
     & nprofiles,       &! in
     & channels,        &! in
     & lprofiles,       &! in
     & profiles,        &! in
     & profiles_k,      &! inout
     & coef,            &! in
     & auxrad%skin,     &! in
     & auxrad%surfair,  &! in
     & auxrad%layer,    &! in
     & rad_skin_k,      &! in
     & rad_surfair_k,   &! in
     & rad_layer_k     ) ! in

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_POLAR_K',1,ZHOOK_HANDLE)

End Subroutine rttov_integrate_polar_k
