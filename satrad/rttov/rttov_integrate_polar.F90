!
Subroutine rttov_integrate_polar( &
      & addcosmic,     &! in
      & nchannels,     &! in
      & nprofiles,     &! in
      & angles,        &! in
      & channels,      &! in
      & lprofiles,     &! in
      & emissivity,    &! in
      & reflectivity,  &! in
      & transmission,  &! in
      & profiles,      &! in
      & aux_prof,      &! in
      & coef,          &! in
      & rad,           &! inout
      & auxrad,        &! in
      & auxrad_stream)  ! inout
  !
  ! Description:
  ! To perform integration of radiative transfer equation
  ! in rttov suite, calculating radiances and brightness temperature
  ! for a polarimetric microwave radiometer (e.g. Windsat)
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
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date         Comment
  ! -------   ----         -------
  !  1,0     02/02/2007  Original code  (RSaunders)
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
        & surftype_land  ,   &
        & surftype_sea   ,   &
        & deg2rad        ,   &
        & pi             ,   &
        & rt8_mode       ,   &
        & min_tau        ,   &
        & min_od
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_types, Only : &
        & rttov_coef        ,&
        & geometry_Type     ,&
        & profile_Type      ,&
        & profile_aux       ,&
        & transmission_Type ,&
        & radiance_Type     ,&
        & radiance_aux 

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  !subroutine arguments:

  Logical,             Intent(in)    :: addcosmic   ! switch for adding cosmic background
  Integer(Kind=jpim),  Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),  Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)     ! Channel indices
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)    ! Profiles indices
  Real(Kind=jprb),     Intent(in)    :: emissivity(nchannels)   ! surface emmissivity
  Real(Kind=jprb),     Intent(in)    :: reflectivity(nchannels) ! surface reflectivity
  Type(geometry_Type), Intent(in)    :: angles(nprofiles)       ! geometry angles
  Type(transmission_Type), Intent(in):: transmission            ! transmittances and single-layer od
  Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles) ! Profiles
  Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof(nprofiles) ! auxillary profiles info.
  Type(rttov_coef),    Intent(in)    :: coef
  Type(radiance_Type), Intent(inout) :: rad    ! radiances (mw/cm-1/ster/sq.m) and BTs
  Type(radiance_aux),  Intent(inout) :: auxrad ! auxillary radiances
  Type(radiance_aux),  Intent(inout) :: auxrad_stream

!INTF

#include "rttov_calcbt.h"
#include "rttov_calcrad.h"

  !
  !local variables
  Real(Kind=jprb) :: rad_tmp
  Real(Kind=jprb) :: meanrad_up
  Real(Kind=jprb) :: meanrad_down
  Real(Kind=jprb) :: rad_up(profiles(1) % nlevels,0:1)
  Real(Kind=jprb) :: rad_dwn(profiles(1) % nlevels,0:1)

  Integer(Kind=jpim) :: i,j,lev,freq,chan,prof,ist
  Integer(Kind=jpim) :: pol_id       ! polarisation indice
  Real(Kind=jprb) :: cfraction(nchannels)        ! cloud fraction
  Real(Kind=jprb) :: pfraction(nchannels)        !
  Real(Kind=jprb) :: rad_down_cloud(profiles(1) % nlevels, nchannels)  ! layer downwelling radiance
  Real(Kind=jprb) :: tau_layer_r
  Real(Kind=jprb) :: tau_layer_rm1
  Real(Kind=jprb) :: od_singlelayer_r
  Type(profile_aux),   Pointer   :: aux ! pointer on auxillary radiances
  Integer(Kind=jpim) :: iv1(nchannels), iv2(nchannels), iv3(nchannels)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header ------------------------------------------------------
  ! initialise radiance structure cloud flag

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_POLAR',0,ZHOOK_HANDLE)

  !----------------------------
  !1. calculate layer radiances
  !----------------------------

  meanrad_up=0.0_JPRB
  meanrad_down=0.0_JPRB

  Call rttov_calcrad( &
        & addcosmic,    &!in
        & nchannels,    &!in
        & nprofiles,    &!in
        & channels,     &!in
        & lprofiles,    &!in
        & profiles,     &!in
        & coef,         &!in
        & auxrad%cosmic,   &!out
        & auxrad%skin,     &!out
        & auxrad%surfair,  &!out
        & auxrad%layer    ) !out 

  rad%clear(:)=0._jprb
  rad%cloudy(:)=0._jprb

  !-------------------------------------
  !2. calculate atmospheric contribution
  !-------------------------------------

  !2.1 layer above top pressure level
  !----------------------------------
  ist = 0_jpim

  Do i = 1, nchannels
    prof=lprofiles(i)
    chan=channels(i)
    auxrad_stream%up(ist,1,i)   = auxrad%layer(1,i) * ( 1.0_JPRB-transmission % tau_layer(1,ist,i))
    tau_layer_r=1.0_JPRB/transmission % tau_layer(1,ist,i)
    auxrad_stream%down(ist,1,i) = auxrad_stream%up(ist,1,i) * tau_layer_r
  
  !-------------------------------------------------------------------------------
  !2.2 layers between standard pressure levels
  !-------------------------------------------------------------------------------
    Do lev = 2, profiles(1) % nlevels
        rad_up(lev,ist) = 0.5_JPRB * (auxrad%layer(lev,i)+auxrad%layer(lev-1,i) )   * &
              & ( transmission % tau_layer(lev-1,ist,i)                    - &
                & transmission % tau_layer(lev,ist,i) ) 

        If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
           tau_layer_rm1=1.0_JPRB/transmission % tau_layer(lev-1,ist,i)
           tau_layer_r=1.0_JPRB/transmission % tau_layer(lev,ist,i)
           rad_dwn(lev,ist) = rad_up(lev,ist) * ( tau_layer_r * tau_layer_rm1 ) 
        Else
           rad_dwn(lev,ist) = 0.0_JPRB
        End If
    enddo

    Do lev = 2, profiles(1) % nlevels
        auxrad_stream%up(ist,lev,i) =                                 &
         & auxrad_stream%up(ist,lev-1,i) + rad_up(lev,ist)
        auxrad_stream%down(ist,lev,i) =                               &
         & auxrad_stream%down(ist,lev-1,i) + rad_dwn(lev,ist)
    end do
! Fill additional output arrays for Phil Watts--------------
  Do lev = 2 , profiles(1) % nlevels 
    If ( transmission % tau_layer(lev,0,i) > min_tau ) Then
       rad%down(lev,i) = auxrad_stream%down(0,lev,i) * transmission % tau_layer(lev,0,i)
    Else
       rad%down(lev,i) = rad%down(lev-1,i) 
    Endif
   rad%surf(lev,i) = auxrad%layer(lev,i)
  enddo        
!-----------------------------------------------------------

 End do    ! End of channels loop
!
 Do i = 1, nchannels
     prof=lprofiles(i)
!    aux  => aux_prof( lprofiles(i) )
     cfraction(i) = aux_prof( prof )%cfraction
     pfraction(i) = aux_prof( prof )%pfraction_surf
     iv3(i) = aux_prof( prof ) % nearestlev_surf - 1
     iv2(i) = aux_prof( prof ) % nearestlev_surf
     iv1(i) = min( profiles(1) % nlevels, iv3(i) )
     If ( pfraction(i) < 0.0_JPRB ) iv3(i) = iv3(i) + 1
 End Do
!
  !-------------------------------------------------------------------------------
  !2.3 near-surface layer
  !-------------------------------------------------------------------------------

  Do i = 1, nchannels
      prof=lprofiles(i)
      chan=channels(i)
      pol_id = coef % fastem_polar(chan) + 1_jpim
    ! add upward and downward parts
      lev = iv3(i)
      meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) )* &
      & ( transmission % tau_layer(lev,ist,i)  - &
      & transmission % tau_surf(ist,i) ) 
      If ( transmission % tau_surf(ist,i) > min_tau ) Then
          rad_tmp = meanrad_up                      / &
          & ( transmission % tau_layer(lev,ist,i)  * &
          & transmission % tau_surf(ist,i) ) 
      Else
          rad_tmp = 0.0_JPRB
      End If

      meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp
      meanrad_up = auxrad_stream%up(ist,lev,i) + meanrad_up
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up = 0.0_jprb
! 
      rad % clear(i) = meanrad_up +meanrad_down * reflectivity(i) * &
         & transmission % tau_surf(ist,i)* transmission % tau_surf(ist,i)  

 ! clear sky radiance without reflection term
 ! without surface contribution at this line

     rad % upclear(i) = meanrad_up
!  Add extra output variables for Phil Watts----------------------
      If ( transmission % tau_surf(0,i) > min_tau ) Then
         rad%down(iv2(i),i) = meanrad_down*transmission%tau_surf(0,i)
      Else
         rad%down(iv2(i),i) = rad%down(iv3(i),i)
      Endif
      rad%surf(iv2(i),i) = auxrad%skin(i)
!-----------------------------------------------------------------
    ! clear sky downwelling radiance
      rad % dnclear(i) = &
           & meanrad_down * transmission % tau_surf(ist,i) 

    ! reflected clear sky downwelling radiance
      rad % reflclear(i) = &
        & rad % dnclear(i) * ( reflectivity(i) )*transmission % tau_surf(ist,i) 
      auxrad_stream%up(ist,iv2(i),i) = meanrad_up
  Enddo

  !-----------------------
  !3. surface contribution
  !-----------------------
  Do i = 1, nchannels
      prof=lprofiles(i)
      rad % clear(i) = rad % clear(i) + &
     & emissivity(i) * transmission % tau_surf(ist,i) * auxrad%skin(i) 
  End Do

  ! clear sky radiance without reflection term
  Do i = 1, nchannels
      prof=lprofiles(i)
      rad % upclear(i) = rad % upclear(i) +&
         & emissivity(i) * transmission % tau_surf(0,i) * auxrad%skin(i) 
  End Do
  !--------------------------------
  !4. cosmic temperature correction
  !--------------------------------
  !calculate planck function corresponding to tcosmic=2.7k
  !deblonde tcosmic for microwave sensors only

  If ( addcosmic ) Then
    Do i = 1, nchannels
      rad % clear(i) = rad % clear(i) +reflectivity(i) * auxrad%cosmic(i)* &
       & transmission % tau_surf(ist,i) * transmission % tau_surf(ist,i) 
    enddo
  Endif

  !---------------------------------------------------
  !5. calculate overcast and "simple" cloudy radiances
  !---------------------------------------------------
  !---------------
  !5.1 Upward part
  !---------------
  ! (levels, channels)
  ! overcast radiance at given cloud top
  rad%up(:,:)= auxrad_stream%up(0,:,:)  ! Phil Watts parameter

  Do i = 1, nchannels
    Do lev=1,profiles(1)%nlevels
      rad % overcast(lev,i)=auxrad_stream%up(0,lev,i)+auxrad%layer(lev,i)*transmission % tau_layer(lev,0,i)
    Enddo
    prof=lprofiles(i)
    lev = aux_prof( prof) % nearestlev_surf
    rad % overcast(lev,i) = auxrad_stream%up(0,lev,i) + transmission  % tau_surf(0,i) * auxrad%surfair(i)

  !--------------------------------------------
  !5.2 Interpolate to given cloud-top pressures
  !--------------------------------------------

     lev = aux_prof( prof) % nearestlev_ctp
     rad%cloudy(i) = rad % overcast(lev,i) * (1.0_JPRB-aux_prof( prof) % pfraction_ctp) + &
          & rad % overcast(lev-1,i) * (aux_prof( prof) % pfraction_ctp)
  End Do

!---------------------------
!6. calculate total radiance
!---------------------------

  rad % total(:) = rad%clear(:) + cfraction(:) * ( rad%cloudy(:) - rad%clear(:) )

!-----------------------------------------------
!6. convert radiances to brightness temperatures
!-----------------------------------------------

  Call rttov_calcbt( &
        & nchannels,  &! in
        & channels,   &! in
        & coef,       &! in
        & rad        ) ! inout 
 
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_POLAR',1,ZHOOK_HANDLE)

End Subroutine rttov_integrate_polar
