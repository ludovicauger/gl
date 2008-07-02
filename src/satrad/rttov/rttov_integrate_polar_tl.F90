Subroutine rttov_integrate_polar_tl( &
      & addcosmic,     &! in
      & nchannels,     &! in
      & nprofiles,     &! in
      & angles,        &! in
      & channels,      &! in
      & lprofiles,     &! in
      & emissivity,    &! in
      & emissivity_tl,    &! in
      & reflectivity,     &! in
      & reflectivity_tl,  &! in
      & transmission,     &! in
      & transmission_tl,  &! in
      & profiles,         &! in
      & profiles_tl,      &! in
      & aux_prof,         &! in
      & aux_prof_tl,      &! in
      & coef,             &! in
      & rad ,             &! in
      & auxrad,           &! in
      & auxrad_stream,    &! inout 
      & auxrad_stream_tl, &! inout 
      & rad_tl)            ! inout  
  !
  ! Description:
  ! To perform TL of integration of radiative transfer equation
  ! in rttov suite, calculating radiances and brightness temperature
  ! for a polarimetric radiometer (e.g. Windsat)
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
  !  1.0     31/05/2007   Original code (R Saunders)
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
        & min_tau        ,   &
        & min_od

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
       
  Use rttov_types, Only :             &
        & geometry_Type              , &
        & rttov_coef                 , &
        & profile_Type               , &
        & profile_aux                , &
        & transmission_Type          , &
        & radiance_Type              , &
        & radiance_aux  

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  !subroutine arguments:
  Logical,             Intent(in)    :: addcosmic
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Real(Kind=jprb),     Intent(in)    :: emissivity(nchannels)
  Real(Kind=jprb),     Intent(in)    :: reflectivity(nchannels)
  Type(geometry_Type), Intent(in)    :: angles(nprofiles)  ! geometry angles
  Type(rttov_coef),    Intent(in)    :: coef
  Type(profile_Type),  Intent(in)  ,Target    :: profiles                    (nprofiles)
  Type(profile_aux) ,  Intent(in)  ,Target    :: aux_prof                    (nprofiles)
  Type(transmission_Type)          ,Intent(in):: transmission                
  Type(radiance_Type), Intent(in)    :: rad
  Type(radiance_aux),  Intent(inout) :: auxrad
  
  Real(Kind=jprb),                Intent(in)    :: emissivity_tl(nchannels)
  Real(Kind=jprb),                Intent(in)    :: reflectivity_tl(nchannels)
  Type(profile_Type),  Intent(in) ,Target   :: profiles_tl(nprofiles)
  Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof_tl(nprofiles)
  Type(transmission_Type)          ,Intent(in)      :: transmission_tl               
  Type(radiance_Type)              ,Intent(inout)   :: rad_tl ! in because of mem allocation
  Type(radiance_aux),  Intent(inout) :: auxrad_stream
  Type(radiance_aux),  Intent(inout) :: auxrad_stream_tl

!INTF

#include "rttov_calcbt_tl.h"
#include "rttov_calcrad_tl.h"

  !local variables:
  Real(Kind=jprb) :: tau_layer_r_tl,od_singlelayer_r_tl
  Real(Kind=jprb) :: tau_layer_r
  Real(Kind=jprb) :: meanrad_up
  Real(Kind=jprb) :: meanrad_down
  Real(Kind=jprb) :: meanrad_down_ref
  Real(Kind=jprb) :: rad_up_tl(profiles(1) % nlevels  , nchannels)
  Real(Kind=jprb) :: rad_tmp,rad_tmp_tl
  Real(Kind=jprb) :: meanrad_up_tl
  Real(Kind=jprb) :: meanrad_down_tl
  Real(Kind=jprb) :: cfraction(nchannels)
  Real(Kind=jprb) :: cfraction_tl(nchannels)
  Real(Kind=jprb) :: zup_tl(profiles(1) % nlevels,nchannels)
  Real(Kind=jprb) :: zdown_tl(profiles(1) % nlevels,nchannels)
  Real(Kind=jprb) :: tau_prod,z4pi_r

  Real(Kind=jprb) :: rad_layer_tl(profiles(1) % nlevels, nchannels)
  Real(Kind=jprb) :: rad_surfair_tl(nchannels)
  Real(Kind=jprb) :: rad_skin_tl(nchannels)
  Real(Kind=jprb) :: rad_down_tl(profiles(1) % nlevels, nchannels)

  Integer(Kind=jpim) :: i,j,lev,prof,chan,ist,pol_id

  Type(profile_aux),   Pointer   :: aux
  Type(profile_aux),   Pointer   :: aux_tl

  real(Kind=jprb)    :: v1(nchannels,profiles(1)%nlevels,2), v2(nchannels), p1, p2
  real(Kind=jprb)    :: pfraction(nchannels)
  integer(Kind=jpim) :: iv1(nchannels), iv2(nchannels), iv3(nchannels)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------
  !-------------------------------------------------------------------------------
  !
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_POLAR_TL',0,ZHOOK_HANDLE)
  z4pi_r = 1.0_JPRB/(4._jprb*pi)
  !----------------------------
  !1. calculate layer radiances
  !----------------------------

  Call rttov_calcrad_tl( &
        & nchannels,    &! in
        & nprofiles,    &! in
        & channels,     &! in
        & lprofiles,    &! in
        & profiles,     &! in
        & profiles_tl,  &! in
        & coef,         &! in
        & auxrad%skin,     &! in
        & auxrad%surfair,  &! in
        & auxrad%layer,    &! in
        & rad_skin_tl,     &! out
        & rad_surfair_tl,  &! out
        & rad_layer_tl    ) ! out  

  rad_tl%clear(:)=0._jprb
  auxrad_stream_tl%cloudy=0._jprb
  !-------------------------------------
  !2. calculate atmospheric contribution
  !--------------------------------------
  Do i = 1, nchannels
     j   = lprofiles(i)
     aux     => aux_prof( j )
     aux_tl  => aux_prof_tl( j )
     cfraction(i)       = aux%cfraction
     cfraction_tl(i)    = aux_tl%cfraction
     pfraction(i)       = aux%pfraction_surf
     iv2(i)             = aux%nearestlev_surf
     iv3(i) = iv2(i) - 1
     If ( pfraction(i) < 0.0_JPRB ) iv3(i) = iv3(i) + 1
  End Do

  !-------------------------------------
  !2.1 layer above top pressure level
  !----------------------------------
  !
  ist = 0_jpim
  Do i = 1, nchannels
    prof=lprofiles(i)
    chan=channels(i)
        zup_tl(1,i)   = rad_layer_tl(1,i)                       * &
                       & ( 1.0_JPRB-transmission % tau_layer(1,ist,i) )            - &
                       & auxrad%layer(1,i) * transmission_tl % tau_layer(1,ist,i)   
        zdown_tl(1,i) = (zup_tl(1,i)     - &
                       & auxrad_stream%down(ist,1,i)                               * &
                       & transmission_tl % tau_layer(1,ist,i))                     / &
                        & transmission % tau_layer(1,ist,i)  
 !-------------------------------------------
 !2.2 layers between standard pressure levels
 !-------------------------------------------

      If ( transmission % tau_layer(1,ist,i) > min_tau ) then
        tau_layer_r=1.0_JPRB/transmission % tau_layer(1,ist,i)
        tau_layer_r_tl = -transmission_tl % tau_layer(1,ist,i) * &
         & tau_layer_r**2
      else
        tau_layer_r_tl = 0.0_JPRB
      endif
      Do lev = 2 , profiles(1) % nlevels
          meanrad_up = 0.5_JPRB * ( auxrad%layer(lev,i)   + auxrad%layer(lev-1,i) )    * &
             & (transmission % tau_layer(lev-1,ist,i)                              - &
             & transmission % tau_layer(lev,ist,i)   ) 

          meanrad_up_tl = 0.5_JPRB *((( auxrad%layer(lev,i)  + auxrad%layer(lev-1,i))  * &
             & ( transmission_tl % tau_layer(lev-1,ist,i)                          - &
             & transmission_tl % tau_layer(lev,ist,i) ))                           + &
             & (( rad_layer_tl(lev,i)   + rad_layer_tl(lev-1,i))                         * &
             & ( transmission % tau_layer(lev-1,ist,i)                             - &
             & transmission % tau_layer(lev,ist,i)    ))) 
          zup_tl(lev,i) = zup_tl(lev-1,i) + meanrad_up_tl             ! RWS

          If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
            tau_prod = transmission % tau_layer(lev,ist,i)                       * &
              & transmission % tau_layer(lev-1,ist,i)          
            v1(i,lev,1) = meanrad_up / tau_prod               !RWS
            v1(i,lev,2) = ( meanrad_up_tl  -        &         
       & meanrad_up * (transmission_tl % tau_layer(lev,ist,i) * transmission % tau_layer(lev-1,ist,i)+ &
       & transmission % tau_layer(lev,ist,i) * transmission_tl % tau_layer(lev-1,ist,i)) / &
       & tau_prod ) / tau_prod 

          Else
            v1(i,lev,1) = 0.0_JPRB
            v1(i,lev,2) = 0.0_JPRB
          End If
          zdown_tl(lev,i) = zdown_tl(lev-1,i) + v1(i,lev,2)
!-----------------------------------------------------------------------------------------

      End Do
  End Do   ! End channels loop

     !2.3 near-surface layer
     !----------------------
     ! add upward and downward parts

  Do i = 1, nchannels
    prof=lprofiles(i)
    chan=channels(i)
    pol_id = coef % fastem_polar(chan) + 1_jpim
    lev = iv3(i)
    meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) ) * &
           & ( transmission % tau_layer(lev,ist,i)                      - &
           & transmission % tau_surf(ist,i) ) 

    meanrad_up_tl = 0.5_JPRB *((( rad_surfair_tl(i)  + rad_layer_tl(lev,i) ) * &
             & ( transmission % tau_layer(lev,ist,i)                         - &
             & transmission % tau_surf(ist,i)         ))                     + &
             & (( auxrad%surfair(i)     + auxrad%layer(lev,i)    )           * &
             & ( transmission_tl % tau_layer(lev,ist,i)                      - &
             & transmission_tl % tau_surf(ist,i)      ))) 

    If ( transmission % tau_surf(ist,i) > min_tau ) Then
        tau_prod = transmission % tau_layer(lev,ist,i)                       * &
                     & transmission % tau_surf(ist,i) 
        rad_tmp = meanrad_up / ( transmission % tau_layer(lev,ist,i)         * &
                     & transmission % tau_surf(ist,i) ) 
        rad_tmp_tl = ( meanrad_up_tl                                         - &
               & meanrad_up * ( transmission_tl % tau_layer(lev,ist,i)       * &
               & transmission % tau_surf(ist,i)                              + &
               & transmission % tau_layer(lev,ist,i)                         * &
               & transmission_tl % tau_surf(ist,i)) /tau_prod ) /tau_prod 
     Else
          rad_tmp    = 0.0_JPRB
          rad_tmp_tl = 0.0_JPRB
     End If

     meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp
     meanrad_down_tl = zdown_tl(lev,i) + rad_tmp_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
     meanrad_up_tl = zup_tl(lev,i) + meanrad_up_tl
     if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

     rad_tl % clear(i) =&
           & meanrad_up_tl +                               &
           & transmission % tau_surf(i,1) * ( reflectivity(i)     *         &
           & ( meanrad_down_tl * transmission % tau_surf(i,1)  +         &
           & 2._JPRB * transmission_tl % tau_surf(i,1) * meanrad_down ) +   &
           & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(i,1)) 

        ! clear sky radiance without reflection term
        ! without surface contribution at this line

     rad_tl % upclear(i) = meanrad_up_tl

        ! reflected clear sky downwelling radiance
     rad_tl % reflclear(i) =  transmission % tau_surf(i,1) *         &
             & ( reflectivity(i) * ( meanrad_down_tl * transmission % tau_surf(i,1) +&
                           & 2.0_JPRB * transmission_tl % tau_surf(i,1) * meanrad_down ) +&
              & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(i,1)) 

     zup_tl(aux%nearestlev_surf,i) = meanrad_up_tl
  End Do

  !-----------------------
  !3. surface contribution
  !-----------------------
 Do i = 1, nchannels
     rad_tl % clear(i) =                                                              &
        & rad_tl % clear(i)                                                              + &
        & auxrad%skin(i) * (emissivity_tl(i) * transmission % tau_surf(ist,i)      + &
        & emissivity(i) * transmission_tl % tau_surf(ist,i))                       + &
        & rad_skin_tl(i) * emissivity(i) * transmission % tau_surf(ist,i) 
 
     rad_tl % upclear(i)                                                                = &
        & rad_tl % upclear(i)                                                              + &
        & auxrad%skin(i) * (emissivity_tl(i) * transmission % tau_surf(0,i)        + &
        & emissivity(i) * transmission_tl % tau_surf(0,i))                         + &
        & rad_skin_tl(i) * emissivity(i) * transmission % tau_surf(0,i)  
 Enddo  
  !--------------------------------
  !4. cosmic temperature correction
  !--------------------------------
  
  !calculate planck function corresponding to tcosmic=2.7k
  !deblonde tcosmic for microwave sensors only

  If ( addcosmic ) Then
    Do i = 1, nchannels
          rad_tl % clear(i)                                                            = &
           & rad_tl % clear(i) + &
           & reflectivity_tl(i) * auxrad%cosmic(i) * transmission % tau_surf(ist,i)* &
           & transmission % tau_surf(ist,i)                                        + &
           & 2 * reflectivity(i)*auxrad%cosmic(i)*transmission_tl % tau_surf(ist,i)* &
           & transmission % tau_surf(ist,i)  
    Enddo
  Endif

  !---------------------------
  !5. calculate total radiance
  !---------------------------

  rad_tl % total(:) = &
        & rad_tl % clear(:) +&
        & cfraction(:)    * ( rad_tl%cloudy(:) - rad_tl%clear(:) ) +&
        & cfraction_tl(:) * ( rad%cloudy(:)    - rad%clear(:) ) 

  !-----------------------------------------------
  !6. convert radiances to brightness temperatures
  !-----------------------------------------------

  Call rttov_calcbt_tl( &
       & nchannels,     &! in
       & channels,      &! in
       & coef,          &! in
       & rad,           &! in
       & rad_tl     )    ! inout 

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_POLAR_TL',1,ZHOOK_HANDLE)

End Subroutine rttov_integrate_polar_tl
