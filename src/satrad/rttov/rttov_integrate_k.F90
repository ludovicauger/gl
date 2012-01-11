Subroutine rttov_integrate_k( &
  & addcosmic,                      &! in
  & opts,                           &
  & nstreams ,                      &! in
  & chanprof,                       &! in
  & emissivity,                     &! in
  & emissivity_k,                   &! inout
  & reflectivity,                   &! in
  & reflectivity_k,                 &! inout
  & fresnrefl   ,                   &! in
  & fresnrefl_k   ,                 &! inout
  & sunglint,                       &
  & sunglint_k,                     &
  & sun,                            &! in
  & transmission_aux,                   &! in
  & transmission_aux_k,                 &! inout
  & transmission_scatt_ir_stream,   &
  & transmission_scatt_ir_stream_k, &
  & profiles,                       &! in
  & profiles_k,                     &! inout
  & aux_prof,                       &! in
  & aux_prof_k,                     &! inout
  & coef,                           &! in
  & raytracing,                     &! i
  & raytracing_k,                   &! in
  & ircld,                          &! in
  & ircld_k,                        &! in
  & rad ,                           &! in
  & auxrad ,                        &! in
  & auxrad_stream,                  &! in
  & auxrad_stream_k,                &! in
  & rad_k           ) ! inout
!
! Description:
! To perform K of integration of radiative transfer equation
! in rttov suite, calculating radiances and brightness temperature.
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
! Eyre J.R. 1991 A fast radiative transfer model for satellite sounding
! systems.  ECMWF Research Dept. Tech. Memo. 176 (available from the
! librarian at ECMWF).
!
! Saunders R.W., M. Matricardi and P. Brunel 1999 An Improved Fast Radiative
! Transfer Model for Assimilation of Satellite Radiance Observations.
! QJRMS, 125, 1407-1425.
!
! Matricardi, M. 2003 RTIASI-4, a new version of the ECMWF fast radiative
! transfer model for the infrared atmospheric sounding interferometer.
! ECMWF Research Dept. Tech. Memo. 425 (available from the librarian at ECMWF)  !
!
! Matricardi, M. 2005 The inclusion of aerosols and clouds in RTIASI, the ECMWF
! fast radiative transfer model for the infrared atmospheric sounding interferometer.
! ECMWF Research Dept. Tech. Memo. 474 (available from the librarian at ECMWF)  !
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!          25/06/91.    Original code.  J.R.EYRE    *ECMWF*
!          21/08/00.    Emissivity and reflectivity handled separately. Steve English
!          31/01/01.    More cloud computations. F. Chevallier
!          23/03/01     New coef. format, new channel numbers (P. Brunel)
!          31/01/01.    More cloud computations. F. Chevallier
!          28/09/01     Cosmic background temp added G.Deblonde
!          18/01/2002   Thread safe (D.Salmond)
!  1.0     01/12/2002   New F90 code with structures (P Brunel A Smith)
!  1.1     02/01/2003   Added comments (R Saunders)
!  1.2     06/05/2003   Init rad%downcld to 0 in section 1 (P  Brunel)
!  1.3     26/09/2003   Modified to allow for multiple polarisations (S English)
!  1.4     10/05/2004   Fixed bug in call to rttov_calcpolarisation (D.Salmond)
!  1.5     06/09/2004   Mods. for Vectorisation (D Salmond ECMWF & B  Carruthers, Cray)
!  1.6     28/02/2005   More improvements to vectorisation (D Dent)
!  1.7     29/03/2005   Add end of header comment (J. Cameron)
!  1.8     03/03/2006   Marco Matricardi (ECMWF):
!             --        IASI capability added.
!             --        Linear in tau approximation for RT equation introduced.
!             --        Solar radiation introduced for IASI and AIRS.
!  1.9     01.07/2006   Marco Matricardi (ECMWF):
!             --        A parameterization of multiple scattering for aerosols
!                       and clouds has been included in RTTOV.
!             --        The "stream method" has been introduced to compute
!                       radiances in presence of partially cloudy layers
!             --        The single scattering of the solar beam has been
!                       introduced.
!          30/08/2006   New version of this routine created based on AD
!  1.10    08/01/2007   Corrected some bugs in the 'old' code (R Saunders)
!  1.11    09/02/2007   Removed polarisation index
!  1.12    13/03/2007   Reintroduced overcast radiance (R Saunders)
!  1.13    27/11/2007   Optimised for IBM/NEC (D Salmond)
!  1.14    17/11/2007   Allowed adjoint/K sensitivity to clear BT/radiance (A Geer)
!  1.15    21/12/2007   Added polarimetric option (R. Saunders)
!  1.16    15/09/2009   User defined ToA. Layers distinct from levels. Top-layer
!                       brought into layer looping to shorten code (P.Rayer)
!  1.17    03/11/2009   Transmittances on levels (A Geer)
!  1.18    02/12/2009   Introduced principal component capability. Pathsat, Pathsun and
!                       related quantities are now layer arrays (Marco Matricardi).
!  1.19    05/07/2010   Remove addsolar flag from profiles structure (J Hocking)
!  1.20    14/10/2010   Remove rt8_mode (J Hocking)
!  1.21    14/12/2010   Use traj0_sta%sun array to flag channels for which solar calculations
!                       should be performed (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
! Imported Type Definitions:

! Adjoint Variables
! transmission_aux_k % tau_surf        |
! transmission_aux_k % tau_level       |
! emissivity_k                     |
! reflectivity_k                   | initialised before calling
! profiles_k                       |
! aux_prof_k                       |




Use rttov_types, Only : &
  & rttov_chanprof ,&
  & rttov_coef     ,&
  & rttov_options,  &
  & profile_Type   ,&
  & profile_aux    ,&
  & transmission_type_aux, &
  & transmission_scatt_ir_type , &
  & sunglint_type   , &
  & radiance_Type   , &
  & ircld_type      , &
  & raytracing_type , &
  & radiance_aux

Use parkind1, Only : jpim, jprb, jplm

!INTF_OFF
Use rttov_const, Only : &
    sensor_id_po,&
    surftype_land,&
    surftype_sea,&
    deg2rad,&
    pi,&
    min_tau,&
    min_od,&
    max_sol_zen
Use yomhook, Only : &
    LHOOK,&
    DR_HOOK
!INTF_ON

Implicit None

!subroutine arguments:
Logical(Kind=jplm),  Intent(in)    :: addcosmic
Type(rttov_options), Intent(in)    :: opts
Integer(Kind=jpim),  Intent(in)    :: nstreams                !
Type(rttov_chanprof), Intent(in) :: chanprof(:)
Type(profile_Type),  Intent(in)    :: profiles(:)
Real(Kind=jprb),     Intent(in)    :: emissivity(size(chanprof))
Real(Kind=jprb),     Intent(in)    :: reflectivity(size(chanprof))
Real(Kind=jprb),     Intent(in)    :: fresnrefl(size(chanprof))
Logical(Kind=jplm),  Intent(in)    :: sun(size(chanprof))
Type(rttov_coef),    Intent(in)    :: coef
Type(profile_aux) ,  Intent(in)    :: aux_prof
Type(transmission_Type_aux), Intent(in)         :: transmission_aux
type(transmission_scatt_ir_type) ,intent(in):: transmission_scatt_ir_stream
Type(ircld_type)                 ,intent(in):: ircld
Type(raytracing_type)            ,intent(in):: raytracing
Type(sunglint_type),  Intent(in)            :: sunglint
Type(sunglint_type),  Intent(inout)         :: sunglint_k
Type(radiance_Type), Intent(in)             :: rad
Type(radiance_aux),  Intent(inout)          :: auxrad
Type(radiance_aux),  Intent(inout)          :: auxrad_stream
Type(radiance_aux),  Intent(inout)          :: auxrad_stream_k

Real(Kind=jprb),             Intent(inout)  :: emissivity_k(size(chanprof))
Real(Kind=jprb),             Intent(inout)  :: reflectivity_k(size(chanprof))
Real(Kind=jprb),             Intent(inout)  :: fresnrefl_k(size(chanprof))

Type(profile_Type), Intent(inout)   :: profiles_k(size(chanprof))
Type(profile_aux) , Intent(inout)   :: aux_prof_k
Type(transmission_Type_aux), Intent(inout)      :: transmission_aux_k
type(transmission_scatt_ir_type) ,intent(inout)  :: transmission_scatt_ir_stream_k
Type(ircld_type)                 ,intent(inout)  :: ircld_k
Type(raytracing_type)            ,intent(inout)  :: raytracing_k
Type(radiance_Type), Intent(inout)  :: rad_k

!INTF_END

#include "rttov_calcbt_ad.intfb.h"
#include "rttov_calcrad_k.intfb.h"

!local variables:
Real(Kind=jprb) :: cfraction(size(chanprof))
Real(Kind=jprb) :: cfraction_k(size(chanprof))
Real(Kind=jprb) :: rad_air_k(profiles(1) % nlevels,size(chanprof))
Real(Kind=jprb) :: rad_surfair_k(size(chanprof))
Real(Kind=jprb) :: rad_skin_k(size(chanprof))
!Real(Kind=jprb) :: rad_up_k(profiles(1) % nlayers, size(chanprof))
!Real(Kind=jprb) :: rad_down_k(profiles(1) % nlayers, size(chanprof))
!Real(Kind=jprb) :: rad_down_cloud_k(profiles(1) % nlayers, size(chanprof))
Real(Kind=jprb) :: zup_k(profiles(1) % nlayers,0:nstreams,size(chanprof))
Real(Kind=jprb) :: zdown_k(profiles(1) % nlayers,0:nstreams,size(chanprof))
Real(Kind=jprb) :: rad_tmp_k(size(chanprof))
!Real(Kind=jprb) :: rad_tmp_k_2d(size(chanprof), profiles(1) % nlayers)
Real(Kind=jprb) :: meanrad_up_k(size(chanprof))
!Real(Kind=jprb) :: meanrad_up_k_2d(size(chanprof), profiles(1) % nlayers)
Real(Kind=jprb) :: meanrad_down_k(size(chanprof))
Real(Kind=jprb) :: z4pi_r, pi_r
Real(Kind=jprb) :: tau_prod
Real(Kind=jprb) :: dtau_lay,daux_lay
Real(Kind=jprb) :: b1_2,b2_2,b3_2
Real(Kind=jprb) :: b1_3(0:nstreams,size(chanprof)),b2_3(0:nstreams,size(chanprof)),b3_3(0:nstreams,size(chanprof))
Real(Kind=jprb) :: b1_k
Real(Kind=jprb) :: b2_k
Real(Kind=jprb) :: b3_k
Real(Kind=jprb) :: auxrad_stream__rad_tmp           (0:nstreams,size(chanprof))
Real(Kind=jprb) :: auxrad_stream__meanrad_up        (0:nstreams,size(chanprof))
Real(Kind=jprb) :: auxrad_stream__meanrad_up_2d     (0:nstreams,size(chanprof),profiles(1) % nlayers)
Real(Kind=jprb) :: auxrad_stream__meanrad_down      (0:nstreams,size(chanprof))
Real(Kind=jprb) :: auxrad_stream__meanrad_down_ref  (0:nstreams,size(chanprof))

Integer(Kind=jpim) :: i,lev,lev1,levm1,lay,lay1,prof,chan,ist
Integer(Kind=jpim) :: pol_id       ! polarisation indice
! redundant
!Integer(Kind=jpim) :: lev2
!Integer(Kind=jpim) :: aux_levels(size(chanprof))
!Integer(Kind=jpim) :: aux_nearestlev_surf(size(chanprof))
!Real(Kind=jprb)    :: aux_pfraction(size(chanprof))
Real(Kind=jprb)    :: od_singlelayer_r

Real(Kind=jprb) :: rad_up_k_chan(size(chanprof),profiles(1) % nlayers,0:nstreams)
Real(Kind=jprb) :: rad_dwn_k_chan(size(chanprof),profiles(1) % nlayers,0:nstreams)
Real(Kind=jprb) :: fac1_2_k
Real(Kind=jprb) :: fac2_2_k
Real(Kind=jprb) :: fac3_2_k
Real(Kind=jprb) :: fac4_2_k
Real(Kind=jprb) :: fac5_2_k
Real(Kind=jprb) :: fac6_2_k
Real(Kind=jprb) :: fac7_2_k
! Type(profile_aux),   Pointer   :: aux
! Type(profile_aux),   Pointer   :: aux_k

Real(Kind=jprb) :: tau_lev, tausun_lev
Real(Kind=jprb) :: tau_levm1, tausun_levm1
Real(Kind=jprb) :: down_k, up_k
  Integer(Kind=jpim) :: nchannels  ! Number of radiances computed (channels used * profiles)
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!- End of header --------------------------------------------------------
!----------------------------------------------------------------------------
! initialise radiance structure cloud flag

! rad_k % lcloud = addcloud
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_K',0_jpim,ZHOOK_HANDLE)
  nchannels = size(chanprof)
z4pi_r = 1.0_JPRB/(4._jprb*pi)
pi_r = 1.0_JPRB/pi

!----------------------------
!9. Convert radiances to BTs
!----------------------------
! if input AD unit is temperature, convert it in radiance
if ( opts%switchrad )  then
  Call rttov_calcbt_ad(  &
    & chanprof,       &! in
    & coef,           &! in
    & rad,            &! in
    & rad_k     )     ! inout
endif

! initialisation of local variables
cfraction_k(:)   = 0._JPRB
rad_air_k(:,:) = 0._JPRB
rad_surfair_k(:) = 0._JPRB
rad_skin_k(:)    = 0._JPRB
!rad_up_k(:,:)         = 0._JPRB
!rad_down_k(:,:)       = 0._JPRB
!rad_down_cloud_k(:,:) = 0._JPRB
b1_k                  = 0._JPRB
b2_k                  = 0._JPRB
b3_k                  = 0._JPRB
rad_k%upclear(:)      = 0._JPRB
rad_k%reflclear(:)    = 0._JPRB
meanrad_up_k(:)       = 0._JPRB
meanrad_down_k(:)     = 0._JPRB
zup_k(:,:,:)          = 0._jprb
zdown_k(:,:,:)        = 0._jprb

Do i = 1, nchannels
  cfraction(i) = aux_prof % s (chanprof(i)%prof)%cfraction
End Do
!---------------------------
!8. calculate total radiance
!---------------------------

If(opts%addaerosl.OR.opts%addclouds)then
  rad_k%cloudy(1:nchannels)=rad_k % total(1:nchannels)
Else
  if(.not.opts%addpc)then
    rad_k%clear(1:nchannels)  = rad_k%clear(1:nchannels) + (1 - cfraction(1:nchannels)) * rad_k%total(1:nchannels)
    rad_k%cloudy(1:nchannels) = cfraction(1:nchannels) * rad_k%total(1:nchannels)
    cfraction_k(1:nchannels)  = ( rad%cloudy(1:nchannels) - rad%clear(1:nchannels) ) * rad_k%total(1:nchannels)
  else
    rad_k%clear(1:nchannels)  = rad_k%clear(1:nchannels) +rad_k%total(1:nchannels)
  endif
Endif

Do i = 1, nchannels
  aux_prof_k % s (i)%cfraction = aux_prof_k % s (i)%cfraction + cfraction_k(i)
End Do

!----------------------------------------
!7. calculate complex cloudy radiances
!----------------------------------------

If(opts%addaerosl.OR.opts%addclouds)then
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    rad_k % clear(i)     = rad_k % clear(i)+rad_k% cloudy(i)*ircld%XSTRCLR(prof)
    ircld_k%XSTRCLR(i)= ircld_k%XSTRCLR(i)+rad_k % cloudy(i)*rad % clear(i)
    do ist=ircld%nstream(prof),1,-1
      if(ist==1)then
        auxrad_stream_k % cloudy(ist,i)=auxrad_stream_k % cloudy(ist,i)  + &
          & rad_k % cloudy(i)*(ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof))

        ircld_k%xstr(ist+1,i)=ircld_k%xstr(ist+1,i)+rad_k % cloudy(i)       * &
          & auxrad_stream % cloudy(ist,i)

        ircld_k%xstr(ist,i)=ircld_k%xstr(ist,i)-rad_k % cloudy(i)           * &
          & auxrad_stream % cloudy(ist,i)

      else
        auxrad_stream_k % cloudy(ist,i)=auxrad_stream_k % cloudy(ist,i)  + &
          & rad_k % cloudy(i)*(ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof))

        ircld_k%xstr(ist+1,i)=ircld_k%xstr(ist+1,i)+rad_k % cloudy(i)       * &
          & auxrad_stream % cloudy(ist,i)

        ircld_k%xstr(ist,i)=ircld_k%xstr(ist,i)-rad_k % cloudy(i)           * &
          & auxrad_stream % cloudy(ist,i)
      endif
    enddo
  End do
  !
Else
  !-------------------------------------------------
  !6. calculate overcast and simple cloudy radiances
  !-------------------------------------------------
  Do i = 1, nchannels
    !    aux     => aux_prof(    chanprof(i)%prof )
    !    aux_k  => aux_prof_k( i )

    !--------------------------------------------
    !6.2 Interpolate to given cloud-top pressures
    !--------------------------------------------
    lay = aux_prof % s (chanprof(i)%prof) % nearestlev_ctp-1
    rad_k%overcast(lay,i)   = rad_k%overcast(lay,i) +&
      & (1 - aux_prof % s (chanprof(i)%prof) % pfraction_ctp) * rad_k%cloudy(i)

    rad_k%overcast(lay-1,i) = rad_k%overcast(lay-1,i) +&
      & aux_prof % s (chanprof(i)%prof) % pfraction_ctp * rad_k%cloudy(i)

    aux_prof_k % s (i) % pfraction_ctp = aux_prof_k % s (i) % pfraction_ctp +&
      & (rad%overcast(lay-1,i)  - rad%overcast(lay,i)) * rad_k%cloudy(i)
  End Do

  !--------------------------------------------
  !6.1 Upwelling radiances
  !--------------------------------------------
  do i=1,nchannels
    do lay=1,profiles(1)%nlayers
      lev = lay+1
      zup_k(lay,0,i)    = zup_k(lay,0,i)    + rad_k % overcast(lay,i)
      rad_air_k(lev,i) = rad_air_k(lev,i) + rad_k % overcast(lay,i)&
        & * transmission_aux % tau_level(lev,0,i)
      transmission_aux_k % tau_level(lev,0,i) = transmission_aux_k % tau_level(lev,0,i) + &
        & rad_k % overcast(lay,i) * auxrad%air(lev,i)
      rad_k % overcast(lay,i) = 0._JPRB
    enddo
  enddo
  
Endif

rad_k % cloudy=0._jprb

!--------------------------------
!5. cosmic temperature correction
!--------------------------------

!calculate planck function corresponding to tcosmic=2.7k
!deblonde tcosmic for microwave sensors only

If ( addcosmic ) Then
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    do ist=ircld%nstream(prof),0,-1
      if(ist==0)then
        reflectivity_k(i) = reflectivity_k(i) + rad_k % clear(i) *&
          & auxrad%cosmic(i) * transmission_aux % tau_surf(ist,i) * transmission_aux % tau_surf(ist,i)

        transmission_aux_k % tau_surf(ist,i) = transmission_aux_k % tau_surf(ist,i) + rad_k % clear(i) *&
          & 2 * reflectivity(i) * auxrad%cosmic(i) * transmission_aux % tau_surf(ist,i)
      else
        reflectivity_k(i)=reflectivity_k(i)+auxrad_stream_k%cloudy(ist,i)   * &
          & auxrad%cosmic(i) * transmission_aux % tau_surf(ist,i)                * &
          & transmission_aux % tau_surf(ist,i)

        transmission_aux_k%tau_surf(ist,i)=transmission_aux_k%tau_surf(ist,i)  + &
          & auxrad_stream_k%cloudy(ist,i)*2*reflectivity(i)*auxrad%cosmic(i)* &
          & transmission_aux % tau_surf(ist,i)
      endif
    enddo
  enddo
Endif

!----------------------------------------------------------------------------------------
! 4. solar contribution
!----------------------------------------------------------------------------------------
if(coef%fmv_model_ver == 9)then
  Do i=1,nchannels
    prof=chanprof(i)%prof
    chan=chanprof(i)%chan
    do ist=ircld%nstream(prof),0,-1
      if(sun(i))then
        if(profiles(prof)%skin%surftype==surftype_sea)then
          if(sunglint % s (prof)%windsp==0)then
            if(ist==0)then
              sunglint_k % s (i)%glint=sunglint_k % s (i)%glint                    + &
                & rad_k % clear(i)*coef % ss_solar_spectrum(chan)            * &
                & transmission_aux % tausun_surf(ist,i)                     * &
                & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
              transmission_aux_k % tausun_surf(ist,i)=                          &
                & transmission_aux_k % tausun_surf(ist,i)                  + &
                & rad_k % clear(i)*coef % ss_solar_spectrum(chan)            * &
                & sunglint % s (prof)%glint * fresnrefl(i)                      * &
                & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
              fresnrefl_k(i)=fresnrefl_k(i)                              + &
                & rad_k % clear(i)*coef % ss_solar_spectrum(chan)            * &
                & sunglint % s (prof)%glint*transmission_aux % tausun_surf(ist,i)* &
                & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
            else
              sunglint_k % s (i)%glint=sunglint_k % s (i)%glint                    + &
                & auxrad_stream_k%cloudy(ist,i)                        * &
                & coef % ss_solar_spectrum(chan)                              * &
                & transmission_aux % tausun_surf(ist,i)                     * &
                & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
              transmission_aux_k % tausun_surf(ist,i)=                          &
                & transmission_aux_k % tausun_surf(ist,i)                  + &
                & auxrad_stream_k%cloudy(ist,i)                        * &
                & coef % ss_solar_spectrum(chan)                              * &
                & sunglint % s (prof)%glint * fresnrefl(i)                      * &
                & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
              fresnrefl_k(i)=fresnrefl_k(i)                              + &
                & auxrad_stream_k%cloudy(ist,i)                        * &
                & coef % ss_solar_spectrum(chan)                              * &
                & sunglint % s (prof)%glint*transmission_aux % tausun_surf(ist,i)* &
                & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

            endif
          else
            if(ist==0)then
              sunglint_k % s (i)%glint=sunglint_k % s (i)%glint                    + &
                & rad_k % clear(i)*coef % ss_solar_spectrum(chan)            * &
                & transmission_aux % tausun_surf(ist,i)*fresnrefl(i)
              transmission_aux_k % tausun_surf(ist,i)=                          &
                & transmission_aux_k % tausun_surf(ist,i)                  + &
                & rad_k % clear(i)*coef % ss_solar_spectrum(chan)            * &
                & sunglint % s (prof)%glint*fresnrefl(i)
              fresnrefl_k(i)=fresnrefl_k(i)                              + &
                & rad_k % clear(i)*coef % ss_solar_spectrum(chan)            * &
                & sunglint % s (prof)%glint*transmission_aux % tausun_surf(ist,i)
            else
              sunglint_k % s (i)%glint=sunglint_k % s (i)%glint                    + &
                & auxrad_stream_k%cloudy(ist,i)                        * &
                & coef % ss_solar_spectrum(chan)                              * &
                & transmission_aux % tausun_surf(ist,i)*fresnrefl(i)
              transmission_aux_k % tausun_surf(ist,i)=                          &
                & transmission_aux_k % tausun_surf(ist,i)                  + &
                & auxrad_stream_k%cloudy(ist,i)                        * &
                & coef % ss_solar_spectrum(chan)                              * &
                & sunglint % s (prof)%glint*fresnrefl(i)
              fresnrefl_k(i)=fresnrefl_k(i)                              + &
                & auxrad_stream_k%cloudy(ist,i)                        * &
                & coef % ss_solar_spectrum(chan)                              * &
                & sunglint % s (prof)%glint*transmission_aux % tausun_surf(ist,i)

            endif
          endif
        else if (profiles(prof)%skin%surftype==surftype_land)then
          if(ist==0)then
            reflectivity_k(i)=reflectivity_k(i)                                + &
              & rad_k % clear(i)*transmission_aux % tausun_surf(ist,i)   * &
              & coef % ss_solar_spectrum(chan)                              * &
              & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
            transmission_aux_k % tausun_surf(ist,i)=                            &
              & transmission_aux_k % tausun_surf(ist,i)                  + &
              & rad_k % clear(i)*reflectivity(i)                           * &
              & coef % ss_solar_spectrum(chan)                              * &
              & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

          else
            reflectivity_k(i)=reflectivity_k(i)                                + &
              & auxrad_stream_k%cloudy(ist,i)                        * &
              & transmission_aux % tausun_surf(ist,i)                     * &
              & coef % ss_solar_spectrum(chan)                              * &
              & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
            transmission_aux_k % tausun_surf(ist,i)=                            &
              & transmission_aux_k % tausun_surf(ist,i)                  + &
              & auxrad_stream_k%cloudy(ist,i)*reflectivity(i)        * &
              & coef % ss_solar_spectrum(chan)                              * &
              & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

          endif
        endif
      endif
    enddo
  enddo
endif

!---------------------------------------------------------------------------------------
! clear sky radiance without reflection term
!---------------------------------------------------------------------------------------

Do i = 1, nchannels
  prof=chanprof(i)%prof
  emissivity_k(i)  = emissivity_k(i) + rad_k % upclear(i)                         * &
    & auxrad%skin(i) * transmission_aux % tau_surf(0,i)
  transmission_aux_k % tau_surf(0,i)    = transmission_aux_k % tau_surf(0,i)   + &
    & rad_k % upclear(i) *auxrad%skin(i) * emissivity(i)
  rad_skin_k(i)    = rad_skin_k(i)   + rad_k % upclear(i)                         * &
    & emissivity(i) * transmission_aux % tau_surf(0,i)
Enddo

!---------------------------------------------------------------------------------------
!3. surface contribution
!---------------------------------------------------------------------------------------
!rad_k % clear(:) = rad_k % clear(:)

Do i = 1, nchannels
  prof=chanprof(i)%prof
  do ist=ircld%nstream(prof),1,-1
    emissivity_k(i)  = emissivity_k(i) + auxrad_stream_k%cloudy(ist,i)    * &
      & auxrad%skin(i) * transmission_aux % tau_surf(ist,i)

    transmission_aux_k % tau_surf(ist,i) = transmission_aux_k%tau_surf(ist,i)+ &
      & auxrad_stream_k%cloudy(ist,i) *auxrad%skin(i) * emissivity(i)

    rad_skin_k(i)    = rad_skin_k(i)   + auxrad_stream_k%cloudy(ist,i)    * &
      & emissivity(i) * transmission_aux % tau_surf(ist,i)
  enddo
Enddo
ist=0
Do i = 1, nchannels
  prof=chanprof(i)%prof
  emissivity_k(i)  = emissivity_k(i) + rad_k % clear(i)                       * &
    & auxrad%skin(i) * transmission_aux % tau_surf(ist,i)

  transmission_aux_k % tau_surf(ist,i)=transmission_aux_k % tau_surf(ist,i)+ &
    & rad_k % clear(i) *auxrad%skin(i) * emissivity(i)

  rad_skin_k(i)    = rad_skin_k(i)   + rad_k % clear(i) *emissivity(i)        * &
    & transmission_aux % tau_surf(ist,i)

Enddo


!---------------------------------------------------------------------------------------
!2.3 near-surface layer
!---------------------------------------------------------------------------------------
! add upward and downward parts

Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  !    aux     => aux_prof( chanprof(i)%prof )
  rad_tmp_k(i) = 0._JPRB

  lev = aux_prof % s (chanprof(i)%prof) % nearestlev_surf - 1
  If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB ) lev = lev + 1

  If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB )then
    lev1=lev
  else
    lev1=lev+1
  endif
  lay=lev-1
  lay1=lev1-1

  !---Repeat direct calculations------------------------------------------------------------

  do ist=1,ircld%nstream(prof)

      if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.                       &
        & transmission_aux % tau_surf(ist,i)<0._JPRB)then

        auxrad_stream__meanrad_up(ist,i) = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%air(lev,i) )   * &
          & ( transmission_aux % tau_level(lev,ist,i)                               -    &
          & transmission_aux % tau_surf(ist,i) )

        If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
          auxrad_stream__rad_tmp(ist,i) = auxrad_stream__meanrad_up(ist,i)           / &
            & ( transmission_aux % tau_level(lev,ist,i)               * &
            & transmission_aux % tau_surf(ist,i) )
        Else
          auxrad_stream__rad_tmp(ist,i)    = 0.0_JPRB
        End If

        auxrad_stream__meanrad_down(ist,i) = auxrad_stream%down(ist,lay,i) + auxrad_stream__rad_tmp(ist,i)

      else if(transmission_aux%od_sfrac(ist,i)<min_od.OR.                            &
        & ((transmission_aux % tau_level(lev,ist,i)                                 - &
        & transmission_aux % tau_surf(ist,i))<min_od))THEN
        auxrad_stream__meanrad_up(ist,i)=0._JPRB
        auxrad_stream__rad_tmp(ist,i) = 0._JPRB
        auxrad_stream__meanrad_down(ist,i) = auxrad_stream%down(ist,lay,i) + auxrad_stream__rad_tmp(ist,i)
        auxrad_stream__meanrad_up(ist,i)   = auxrad_stream%up(ist,lay,i) + auxrad_stream__meanrad_up(ist,i)
      else
        B1_3(ist,i)=auxrad%air(lev,i)                          * &
          & (transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))
        B2_3(ist,i)=(auxrad%surfair(i)-auxrad%air(lev,i))      * &
          & transmission_aux % tau_surf(ist,i)
        B3_3(ist,i)=(auxrad%surfair(i)-auxrad%air(lev,i))      * &
          & (transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))/(transmission_aux %od_sfrac (ist,i))
        auxrad_stream__meanrad_up(ist,i)=B1_3(ist,i)                            - &
          & B2_3(ist,i)                                            + &
          & B3_3(ist,i)

        IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN
          auxrad_stream__rad_tmp(ist,i) = &
            & (B1_3(ist,i)-B3_3(ist,i))          / &
            & (transmission_aux % tau_level(lev,ist,i)                                 * &
            & transmission_aux % tau_surf(ist,i))                                      + &
            & B2_3(ist,i)/(transmission_aux % tau_surf(ist,i))**2
        ELSE
          auxrad_stream__rad_tmp(ist,i) = 0._JPRB
        ENDIF

        auxrad_stream__meanrad_down(ist,i) = auxrad_stream%down(ist,lay,i) + auxrad_stream__rad_tmp(ist,i)
        auxrad_stream__meanrad_up(ist,i)   = auxrad_stream%up(ist,lay,i) + auxrad_stream__meanrad_up(ist,i)
      endif

      !---Scattering of the solar beam----------------------------------------------------------

      if(opts%addaerosl.or.opts%addclouds)then
        if(sun(i))then

          !--------------Upward single scattering of the solar beam---------------------------------

          auxrad_stream%fac1_3(ist,i)=                                        &
            & coef % ss_solar_spectrum(chan)                                       * &
            & transmission_scatt_ir_stream%azphacup(ist,i,lay)*z4pi_r

          auxrad_stream%fac2_3(ist,i)=                                        &
            & transmission_scatt_ir_stream%ssa(ist,i,lay)

          auxrad_stream%fac3_3(ist,i)=                                        &
            & raytracing%pathsat(lay,prof)                                        / &
            & (raytracing%pathsun(lay,prof)+raytracing%pathsat(lay,prof))

          auxrad_stream%fac4_3(ist,i)=                                        &
            & exp(-transmission_aux % odsun_sfrac(ist,i))

          auxrad_stream%fac5_3(ist,i)=                                        &
            & exp(-transmission_aux % od_sfrac(ist,i))

          auxrad_stream%fac6_3(ist,i)=                                        &
            & coef % ss_solar_spectrum(chan)                                      * &
            & transmission_scatt_ir_stream%azphacdo(ist,i,lay)*z4pi_r

          auxrad_stream__meanrad_up(ist,i)=auxrad_stream__meanrad_up(ist,i)+auxrad_stream%fac1_3(ist,i)* &
            & auxrad_stream%fac2_3(ist,i)                                   * &
            & auxrad_stream%fac3_3(ist,i)                                   * &
            & (transmission_aux % tausun_level(lev,ist,i)                       - &
            & transmission_aux % tausun_surf(ist,i))

          !--------------Downward single scattering of the solar beam-------------------------------

          if(raytracing%pathsat(lay1,prof) /=                                     &
            & raytracing%pathsun(lay1,prof))then
            auxrad_stream%fac7_3(ist,i)=                                      &
              & raytracing%pathsat(lay1,prof)                                / &
              & (raytracing%pathsun(lay1,prof)                               - &
              & raytracing%pathsat(lay1,prof))
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            auxrad_stream__meanrad_down(ist,i)=auxrad_stream__meanrad_down(ist,i)      + &
              & auxrad_stream%fac6_3(ist,i)                              * &
              & auxrad_stream%fac2_3(ist,i)                              * &
              & auxrad_stream%fac7_3(ist,i)                              * &
              & (auxrad_stream%fac5_3(ist,i)                             - &
              & auxrad_stream%fac4_3(ist,i))                             * &
              & transmission_aux %tausun_level(lev,ist,i)                    / &
              & (transmission_aux %tau_level(lev,ist,i)                      * &
              & transmission_aux %tau_surf(ist,i))
            endif
            auxrad_stream__meanrad_down_ref(ist,i)=auxrad_stream__meanrad_down(ist,i)

            if(auxrad_stream__meanrad_down(ist,i)<0._jprb)then
              auxrad_stream__meanrad_down(ist,i)=0._jprb
            endif

          else
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            auxrad_stream__meanrad_down(ist,i)=auxrad_stream__meanrad_down(ist,i)      + &
              & auxrad_stream%fac6_3(ist,i)                              * &
              & auxrad_stream%fac2_3(ist,i)                              * &
              & auxrad_stream%fac4_3(ist,i)                              * &
              & transmission_aux %tausun_level(lev,ist,i)                    * &
              & transmission_aux % odsun_sfrac(ist,i)                        / &
              & (transmission_aux %tau_level(lev,ist,i)                      * &
              & transmission_aux %tau_surf(ist,i))
          endif
            auxrad_stream__meanrad_down_ref(ist,i)=auxrad_stream__meanrad_down(ist,i)

            if(auxrad_stream__meanrad_down(ist,i)<0._jprb)then
              auxrad_stream__meanrad_down(ist,i)=0._jprb
            endif

          endif
        endif
      endif
  enddo   ! ist
end do    ! chan
ist=0
!cdir nodep
Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
  !    aux     => aux_prof( chanprof(i)%prof )
  rad_tmp_k(i) = 0._JPRB

  !---Repeat direct calculations------------------------------------------------------------


    lev = aux_prof % s (chanprof(i)%prof) % nearestlev_surf - 1
    If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB ) lev = lev + 1
    If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB )then
      lev1=lev
    else
      lev1=lev+1
    endif
    lay=lev-1
    lay1=lev1-1


    if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.                       &
      & transmission_aux % tau_surf(ist,i)<0._JPRB)then

      auxrad_stream__meanrad_up(ist,i) = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%air(lev,i) )   * &
        & ( transmission_aux % tau_level(lev,ist,i)                               -    &
        & transmission_aux % tau_surf(ist,i) )

      If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
        auxrad_stream__rad_tmp(ist,i) = auxrad_stream__meanrad_up(ist,i)           / &
          & ( transmission_aux % tau_level(lev,ist,i)               * &
          & transmission_aux % tau_surf(ist,i) )
      Else
        auxrad_stream__rad_tmp(ist,i)    = 0.0_JPRB
      End If

      auxrad_stream__meanrad_down(ist,i) = auxrad_stream%down(ist,lay,i) + auxrad_stream__rad_tmp(ist,i)
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) auxrad_stream__meanrad_up(ist,i) = 0.0_jprb
    else if(transmission_aux%od_sfrac(ist,i)<min_od.OR.                            &
      & ((transmission_aux % tau_level(lev,ist,i)                                 - &
      & transmission_aux % tau_surf(ist,i))<min_od))THEN
      auxrad_stream__meanrad_up(ist,i)=0._JPRB
      auxrad_stream__rad_tmp(ist,i) = 0._JPRB
      auxrad_stream__meanrad_down(ist,i) = auxrad_stream%down(ist,lay,i) + auxrad_stream__rad_tmp(ist,i)
      auxrad_stream__meanrad_up(ist,i)   = auxrad_stream%up(ist,lay,i) + auxrad_stream__meanrad_up(ist,i)
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) auxrad_stream__meanrad_up(ist,i) = 0.0_jprb
    else
      B1_3(ist,i)=auxrad%air(lev,i)                          * &
        & (transmission_aux % tau_level(lev,ist,i)                                 - &
        & transmission_aux % tau_surf(ist,i))
      B2_3(ist,i)=(auxrad%surfair(i)-auxrad%air(lev,i))      * &
        & transmission_aux % tau_surf(ist,i)
      B3_3(ist,i)=(auxrad%surfair(i)-auxrad%air(lev,i))      * &
        & (transmission_aux % tau_level(lev,ist,i)                                 - &
        & transmission_aux % tau_surf(ist,i))/(transmission_aux %od_sfrac (ist,i))
      auxrad_stream__meanrad_up(ist,i)=B1_3(ist,i)                            - &
        & B2_3(ist,i)                                            + &
        & B3_3(ist,i)

      IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN
        auxrad_stream__rad_tmp(ist,i) = &
          & (B1_3(ist,i)-B3_3(ist,i))          / &
          & (transmission_aux % tau_level(lev,ist,i)                                 * &
          & transmission_aux % tau_surf(ist,i))                                      + &
          & B2_3(ist,i)/(transmission_aux % tau_surf(ist,i))**2
      ELSE
        auxrad_stream__rad_tmp(ist,i) = 0._JPRB
      ENDIF

      auxrad_stream__meanrad_down(ist,i) = auxrad_stream%down(ist,lay,i) + auxrad_stream__rad_tmp(ist,i)
      auxrad_stream__meanrad_up(ist,i)   = auxrad_stream%up(ist,lay,i) + auxrad_stream__meanrad_up(ist,i)
    endif

    !---Scattering of the solar beam----------------------------------------------------------

    if(opts%addaerosl.or.opts%addclouds)then
      if(sun(i))then

        !--------------Upward single scattering of the solar beam---------------------------------

        auxrad_stream%fac1_3(ist,i)=                                        &
          & coef % ss_solar_spectrum(chan)                                       * &
          & transmission_scatt_ir_stream%azphacup(ist,i,lay)*z4pi_r

        auxrad_stream%fac2_3(ist,i)=                                        &
          & transmission_scatt_ir_stream%ssa(ist,i,lay)

        auxrad_stream%fac3_3(ist,i)=                                        &
          & raytracing%pathsat(lay,prof)                                        / &
          & (raytracing%pathsun(lay,prof)+raytracing%pathsat(lay,prof))

        auxrad_stream%fac4_3(ist,i)=                                        &
          & exp(-transmission_aux % odsun_sfrac(ist,i))

        auxrad_stream%fac5_3(ist,i)=                                        &
          & exp(-transmission_aux % od_sfrac(ist,i))

        auxrad_stream%fac6_3(ist,i)=                                        &
          & coef % ss_solar_spectrum(chan)                                      * &
          & transmission_scatt_ir_stream%azphacdo(ist,i,lay)*z4pi_r

        auxrad_stream__meanrad_up(ist,i)=auxrad_stream__meanrad_up(ist,i)+auxrad_stream%fac1_3(ist,i)* &
          & auxrad_stream%fac2_3(ist,i)                                   * &
          & auxrad_stream%fac3_3(ist,i)                                   * &
          & (transmission_aux % tausun_level(lev,ist,i)                       - &
          & transmission_aux % tausun_surf(ist,i))
        !--------------Downward single scattering of the solar beam-------------------------------

        if(raytracing%pathsat(lay1,prof) /=                                     &
          & raytracing%pathsun(lay1,prof))then
          auxrad_stream%fac7_3(ist,i)=                                      &
            & raytracing%pathsat(lay1,prof)                                / &
            & (raytracing%pathsun(lay1,prof)                               - &
            & raytracing%pathsat(lay1,prof))
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
          auxrad_stream__meanrad_down(ist,i)=auxrad_stream__meanrad_down(ist,i)      + &
            & auxrad_stream%fac6_3(ist,i)                              * &
            & auxrad_stream%fac2_3(ist,i)                              * &
            & auxrad_stream%fac7_3(ist,i)                              * &
            & (auxrad_stream%fac5_3(ist,i)                             - &
            & auxrad_stream%fac4_3(ist,i))                             * &
            & transmission_aux %tausun_level(lev,ist,i)                    / &
            & (transmission_aux %tau_level(lev,ist,i)                      * &
            & transmission_aux %tau_surf(ist,i))
          endif
          auxrad_stream__meanrad_down_ref(ist,i)=auxrad_stream__meanrad_down(ist,i)

          if(auxrad_stream__meanrad_down(ist,i)<0._jprb)then
            auxrad_stream__meanrad_down(ist,i)=0._jprb
          endif

        else
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
          auxrad_stream__meanrad_down(ist,i)=auxrad_stream__meanrad_down(ist,i)      + &
            & auxrad_stream%fac6_3(ist,i)                              * &
            & auxrad_stream%fac2_3(ist,i)                              * &
            & auxrad_stream%fac4_3(ist,i)                              * &
            & transmission_aux %tausun_level(lev,ist,i)                    * &
            & transmission_aux % odsun_sfrac(ist,i)                        / &
            & (transmission_aux %tau_level(lev,ist,i)                      * &
            & transmission_aux %tau_surf(ist,i))
          endif
          auxrad_stream__meanrad_down_ref(ist,i)=auxrad_stream__meanrad_down(ist,i)

          if(auxrad_stream__meanrad_down(ist,i)<0._jprb)then
            auxrad_stream__meanrad_down(ist,i)=0._jprb
          endif

        endif
      endif
    endif
end do

!-End of direct calculations--------------------------------------------------------------

Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
  !   aux     => aux_prof(    chanprof(i)%prof )
  !   aux_k   => aux_prof_k ( chanprof(i)%prof )

  do ist=ircld%nstream(prof),1,-1
    ! add upward and downward parts
    lev = aux_prof % s (chanprof(i)%prof) % nearestlev_surf - 1
    If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB ) lev = lev + 1
    If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB )then
      lev1=lev
    else
      lev1=lev+1
    endif
    lay=lev-1
    lay1=lev1-1

    meanrad_up_k(i) =meanrad_up_k(i)                                               + &
      & zup_k(aux_prof % s (chanprof(i)%prof) % nearestlev_surf-1,ist,i)
      meanrad_up_k(i)=meanrad_up_k(i)+auxrad_stream_k%cloudy(ist,i)
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up_k(i) = 0.0_jprb
      meanrad_down_k(i)=meanrad_down_k(i)+ auxrad_stream_k%cloudy(ist,i)* &
        & transmission_aux % tau_surf(ist,i)*transmission_aux % tau_surf(ist,i) * &
        & reflectivity(i)

      transmission_aux_k % tau_surf(ist,i)  =                                       &
        & transmission_aux_k % tau_surf(ist,i)                                   + &
        & auxrad_stream_k%cloudy(ist,i)                                      * &
        & 2._JPRB*transmission_aux % tau_surf(ist,i)*reflectivity(i)              * &
        & auxrad_stream__meanrad_down(ist,i)

      reflectivity_k(i) = reflectivity_k(i) + auxrad_stream_k%cloudy(ist,i) * &
        & transmission_aux % tau_surf(ist,i)*transmission_aux % tau_surf(ist,i) * &
        & auxrad_stream__meanrad_down(ist,i)

! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim )meanrad_up_k(i) = 0.0_jprb
      !-----Scattering of the solar beam----------------------------------------------------------

      if(opts%addaerosl.or.opts%addclouds)then
        if(sun(i))then

          !--------------Downward single scattering of the solar beam-------------------------------

          if(raytracing%pathsat(lay1,prof) /=                                      &
            & raytracing%pathsun(lay1,prof))then

            if(auxrad_stream__meanrad_down_ref(ist,i)<0._jprb)then
              meanrad_down_k(i)=0._jprb
            endif
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            transmission_aux_k %tau_surf(ist,i)=                                  &
              & transmission_aux_k %tau_surf(ist,i)                               - &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac7_3(ist,i)                                    * &
              & (auxrad_stream%fac5_3(ist,i)                                   - &
              & auxrad_stream%fac4_3(ist,i))                                   * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i)**2)

            transmission_aux_k %tau_level(lev,ist,i)=                             &
              & transmission_aux_k %tau_level(lev,ist,i)                          - &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac7_3(ist,i)                                    * &
              & (auxrad_stream%fac5_3(ist,i)                                   - &
              & auxrad_stream%fac4_3(ist,i))                                   * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)**2                         * &
              & transmission_aux %tau_surf(ist,i))

            transmission_aux_k %tausun_level(lev,ist,i)=                          &
              & transmission_aux_k %tausun_level(lev,ist,i)                       + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac7_3(ist,i)                                    * &
              & (auxrad_stream%fac5_3(ist,i)                                   - &
              & auxrad_stream%fac4_3(ist,i))                                   / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac4_3(ist,i)                                   = &
              & auxrad_stream_k%fac4_3(ist,i)                                 - &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac7_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac5_3(ist,i) =                                   &
              & auxrad_stream_k%fac5_3(ist,i)                                 + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac7_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac7_3(ist,i)=                                    &
              & auxrad_stream_k%fac7_3(ist,i)                                 + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & (auxrad_stream%fac5_3(ist,i)                                   - &
              & auxrad_stream%fac4_3(ist,i))                                   * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac2_3(ist,i)=                                    &
              & auxrad_stream_k%fac2_3(ist,i)                                 + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac7_3(ist,i)                                    * &
              & (auxrad_stream%fac5_3(ist,i)                                   - &
              & auxrad_stream%fac4_3(ist,i))                                   * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac6_3(ist,i)=                                    &
              & auxrad_stream_k%fac6_3(ist,i)                                 + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac7_3(ist,i)                                    * &
              & (auxrad_stream%fac5_3(ist,i)                                   - &
              & auxrad_stream%fac4_3(ist,i))                                   * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            raytracing_k%pathsat(lay1,i)= raytracing_k%pathsat(lay1,i) + &
              & auxrad_stream_k%fac7_3(ist,i)                                 * &
              & raytracing%pathsun(lay1,prof)/ &
              & (raytracing%pathsun(lay1,prof)-raytracing%pathsat(lay1,prof))**2

            raytracing_k%pathsun(lay1,i)=raytracing_k%pathsun(lay1,i)  - &
              & auxrad_stream_k%fac7_3(ist,i)                                 * &
              & raytracing%pathsat(lay1,prof)/ &
              & (raytracing%pathsun(lay1,prof)-raytracing%pathsat(lay1,prof))**2
            endif
          else
            if(auxrad_stream__meanrad_down_ref(ist,i)<0._jprb)then
              meanrad_down_k(i)=0._jprb
            endif
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            transmission_aux_k %tau_surf(ist,i)=                                  &
              & transmission_aux_k %tau_surf(ist,i)                               - &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac4_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          * &
              & transmission_aux % odsun_sfrac(ist,i)                              / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i)**2)

            transmission_aux_k %tau_level(lev,ist,i)=                             &
              & transmission_aux_k %tau_level(lev,ist,i)                          - &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac4_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          * &
              & transmission_aux % odsun_sfrac(ist,i)                              / &
              & (transmission_aux %tau_level(lev,ist,i)**2                         * &
              & transmission_aux %tau_surf(ist,i))

            transmission_aux_k % odsun_sfrac(ist,i)=                              &
              & transmission_aux_k % odsun_sfrac(ist,i)                           + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac4_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            transmission_aux_k %tausun_level(lev,ist,i)=                          &
              & transmission_aux_k %tausun_level(lev,ist,i)                       + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac4_3(ist,i)                                    * &
              & transmission_aux % odsun_sfrac(ist,i)                              / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac4_3(ist,i)=                                    &
              & auxrad_stream_k%fac4_3(ist,i)                                 + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          * &
              & transmission_aux % odsun_sfrac(ist,i)                              / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac2_3(ist,i)=                                    &
              & auxrad_stream_k%fac2_3(ist,i)                                 + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac6_3(ist,i)                                    * &
              & auxrad_stream%fac4_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          * &
              & transmission_aux % odsun_sfrac(ist,i)                              / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))

            auxrad_stream_k%fac6_3(ist,i)                                   = &
              & auxrad_stream_k%fac6_3(ist,i)                                 + &
              & meanrad_down_k(i)                                                   * &
              & auxrad_stream%fac2_3(ist,i)                                    * &
              & auxrad_stream%fac4_3(ist,i)                                    * &
              & transmission_aux %tausun_level(lev,ist,i)                          * &
              & transmission_aux % odsun_sfrac(ist,i)                              / &
              & (transmission_aux %tau_level(lev,ist,i)                            * &
              & transmission_aux %tau_surf(ist,i))
            endif
          endif

          !--------------Upward single scattering of the solar beam---------------------------------

          transmission_aux_k % tausun_level(lev,ist,i)=                          &
            & transmission_aux_k % tausun_level(lev,ist,i)+meanrad_up_k(i)     * &
            & auxrad_stream%fac1_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac3_3(ist,i)

          transmission_aux_k % tausun_surf(ist,i)=                               &
            & transmission_aux_k % tausun_surf(ist,i)     -meanrad_up_k(i)     * &
            & auxrad_stream%fac1_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac3_3(ist,i)

          auxrad_stream_k%fac3_3(ist,i)=                                     &
            & auxrad_stream_k%fac3_3(ist,i)                                 + &
            & meanrad_up_k(i)                                                     * &
            & auxrad_stream%fac1_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & (transmission_aux % tausun_level(lev,ist,i)                        - &
            & transmission_aux % tausun_surf(ist,i))

          auxrad_stream_k%fac2_3(ist,i)=                                     &
            & auxrad_stream_k%fac2_3(ist,i)                                 + &
            & meanrad_up_k(i)                                                     * &
            & auxrad_stream%fac1_3(ist,i)                                    * &
            & auxrad_stream%fac3_3(ist,i)                                    * &
            & (transmission_aux % tausun_level(lev,ist,i)                        - &
            & transmission_aux % tausun_surf(ist,i))

          auxrad_stream_k%fac1_3(ist,i)=                                     &
            & auxrad_stream_k%fac1_3(ist,i)                                 + &
            & meanrad_up_k(i)                                                     * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac3_3(ist,i)                                    * &
            & (transmission_aux % tausun_level(lev,ist,i)                        - &
            & transmission_aux % tausun_surf(ist,i))


          transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)               = &
            & transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)            + &
            & auxrad_stream_k%fac6_3(ist,i)*coef % ss_solar_spectrum(chan)  * &
            & z4pi_r

          transmission_aux_k % od_sfrac(ist,i)                                 = &
            & transmission_aux_k % od_sfrac(ist,i)                              - &
            & auxrad_stream_k%fac5_3(ist,i)                                 * &
            & exp(-transmission_aux % od_sfrac(ist,i))

          transmission_aux_k % odsun_sfrac(ist,i)=                               &
            & transmission_aux_k % odsun_sfrac(ist,i)                           - &
            & auxrad_stream_k%fac4_3(ist,i)                                 * &
            & exp(-transmission_aux % odsun_sfrac(ist,i))

          raytracing_k%pathsat(lay,i)                                        = &
            & raytracing_k%pathsat(lay,i)+auxrad_stream_k%fac3_3(ist,i)* &
            & raytracing%pathsun(lay,prof)                                        / &
            & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

          raytracing_k%pathsun(lay,i)                                        = &
            & raytracing_k%pathsun(lay,i)-auxrad_stream_k%fac3_3(ist,i)* &
            & raytracing%pathsat(lay,prof)                                        / &
            & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

          transmission_scatt_ir_stream_k%ssa(ist,i,lay)                    = &
            & transmission_scatt_ir_stream_k%ssa(ist,i,lay)                 + &
            & auxrad_stream_k%fac2_3(ist,i)

          transmission_scatt_ir_stream_k%azphacup(ist,i,lay)               = &
            & transmission_scatt_ir_stream_k%azphacup(ist,i,lay)            + &
            & auxrad_stream_k%fac1_3(ist,i)*coef % ss_solar_spectrum(chan)  * &
            & z4pi_r
        endif   ! end Sol
      endif     ! end Aer/Cld

      if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.                       &
        & transmission_aux % tau_surf(ist,i)<0._JPRB)then

        zup_k(lay,ist,i)  =zup_k(lay,ist,i)  + &
          & meanrad_up_k(i)
        zdown_k(lay,ist,i)=zdown_k(lay,ist,i)+ &
          & meanrad_down_k(i)
        rad_tmp_k(i)      = rad_tmp_k(i) + meanrad_down_k(i)                  ! cor 28/11

        meanrad_down_k(i) = 0._JPRB

        ! on peut creer une variable intermediaire pour gagner
        ! du temps rad_tmp_k * auxrad_stream__meanrad_up / (tau_prod*tau_prod)

        If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
          tau_prod = transmission_aux % tau_level(lev,ist,i)                       * &
            & transmission_aux % tau_surf(ist,i)
          meanrad_up_k(i) = meanrad_up_k(i) + rad_tmp_k(i)                        / &
            & tau_prod
          transmission_aux_k % tau_level(lev,ist,i) =                               &
            & transmission_aux_k % tau_level(lev,ist,i) - rad_tmp_k(i)             * &
            & auxrad_stream__meanrad_up(ist,i) *  transmission_aux % tau_surf(ist,i)                / &
            & (tau_prod*tau_prod)
          transmission_aux_k % tau_surf(ist,i)      =                               &
            & transmission_aux_k % tau_surf(ist,i)      - rad_tmp_k(i)             * &
            & auxrad_stream__meanrad_up(ist,i)*transmission_aux%tau_level(lev,ist,i)                / &
            & (tau_prod*tau_prod)
          rad_tmp_k(i) = 0.0_JPRB
        Else
          rad_tmp_k(i) = 0.0_JPRB
        End If

        ! on peut creer une variable intermediaire pour gagner
        ! du temps 0.5 * meanrad_up_k * ( auxrad%surfair(i) + auxrad%air(lev,i)
        ! rad_surfair_k(i) est certainement inutile car plus utilise
        rad_surfair_k(i)   = rad_surfair_k(i)   + 0.5_JPRB * meanrad_up_k(i)      * &
          & ( transmission_aux % tau_level(lev,ist,i)                                - &
          & transmission_aux % tau_surf(ist,i) )

        rad_air_k(lev,i) = rad_air_k(lev,i) + 0.5_JPRB * meanrad_up_k(i)      * &
          & ( transmission_aux % tau_level(lev,ist,i)                                - &
          & transmission_aux % tau_surf(ist,i) )

        transmission_aux_k % tau_level(lev,ist,i) =                                 &
          & transmission_aux_k % tau_level(lev,ist,i) + 0.5_JPRB * meanrad_up_k(i) * &
          & ( auxrad%surfair(i) + auxrad%air(lev,i) )

        transmission_aux_k % tau_surf(ist,i)      =                                 &
          & transmission_aux_k % tau_surf(ist,i)     - 0.5_JPRB * meanrad_up_k(i)  * &
          & ( auxrad%surfair(i) + auxrad%air(lev,i) )

        meanrad_up_k(i) = 0._JPRB

      else
        if(transmission_aux%od_sfrac(ist,i)<min_od.OR.                               &
          & ((transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))<min_od))THEN
          zup_k(lay,ist,i)=zup_k(lay,ist,i)  + &
            & meanrad_up_k(i)
          zdown_k(lay,ist,i)=                                      &
            & zdown_k(lay,ist,i)      + &
            & meanrad_down_k(i)
          rad_tmp_k(i)=rad_tmp_k(i)+meanrad_down_k(i)

          rad_tmp_k(i)     = 0.0_JPRB
          meanrad_up_k     = 0.0_JPRB
          meanrad_down_k(i)= 0.0_JPRB

        else

          zup_k(lay,ist,i)=zup_k(lay,ist,i)  + &
            & meanrad_up_k(i)
          zdown_k(lay,ist,i)=                                      &
            & zdown_k(lay,ist,i)      + &
            & meanrad_down_k(i)
          rad_tmp_k(i)=rad_tmp_k(i)+meanrad_down_k(i)

          meanrad_down_k(i)=0._jprb

          IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN
            B1_k=rad_tmp_k(i)/(transmission_aux % tau_level(lev,ist,i)     * &
              & transmission_aux % tau_surf(ist,i))
            B3_k=-rad_tmp_k(i)/(transmission_aux % tau_level(lev,ist,i)     * &
              & transmission_aux % tau_surf(ist,i))
            B2_k=rad_tmp_k(i)/(transmission_aux % tau_surf(ist,i))**2

            transmission_aux_k % tau_surf(ist,i)=                                   &
              & transmission_aux_k % tau_surf(ist,i)                                 - &
              & rad_tmp_k(i)*2*B2_3(ist,i)                         / &
              & (transmission_aux % tau_surf(ist,i))**3
            transmission_aux_k % tau_level(lev,ist,i)=                              &
              & transmission_aux_k % tau_level(lev,ist,i)                            - &
              & rad_tmp_k(i)                                                           * &
              & (B1_3(ist,i)-B3_3(ist,i))       / &
              & (transmission_aux % tau_level(lev,ist,i)**2                           * &
              & transmission_aux % tau_surf(ist,i))

            transmission_aux_k % tau_surf(ist,i)=                                   &
              & transmission_aux_k % tau_surf(ist,i)                                 - &
              & rad_tmp_k(i)                                                           * &
              & (B1_3(ist,i)-B3_3(ist,i))       / &
              & (transmission_aux % tau_level(lev,ist,i)                              * &
              & transmission_aux % tau_surf(ist,i)**2)
            rad_tmp_k(i)=0._JPRB
          ELSE
            B1_k=0.0_JPRB
            B2_k=0.0_JPRB
            B3_k=0.0_JPRB
            rad_tmp_k(i)=0._JPRB
          ENDIF

          B1_k=B1_k+meanrad_up_k(i)
          B2_k=B2_k-meanrad_up_k(i)
          B3_k=B3_k+meanrad_up_k(i)

          meanrad_up_k(i)=0._JPRB

          transmission_aux_k %od_sfrac (ist,i)=                                     &
            & transmission_aux_k %od_sfrac (ist,i)                                 - &
            & B3_k*(auxrad%surfair(i)-auxrad%air(lev,i))                           * &
            & (transmission_aux % tau_level(lev,ist,i)                              - &
            & transmission_aux % tau_surf(ist,i))                                   / &
            & (transmission_aux %od_sfrac (ist,i)**2)

          transmission_aux_k % tau_surf(ist,i)=                                     &
            & transmission_aux_k % tau_surf(ist,i)-B3_k                           * &
            & (auxrad%surfair(i)-auxrad%air(lev,i))                                 / &
            & (transmission_aux %od_sfrac (ist,i))

          transmission_aux_k % tau_level(lev,ist,i)=                                &
            & transmission_aux_k % tau_level(lev,ist,i)                            + &
            & B3_k*(auxrad%surfair(i)-auxrad%air(lev,i))                           / &
            & (transmission_aux %od_sfrac (ist,i))

          rad_air_k(lev,i)=rad_air_k(lev,i)-B3_k                              * &
            & (transmission_aux % tau_level(lev,ist,i)                              - &
            & transmission_aux % tau_surf(ist,i))                                   / &
            & (transmission_aux %od_sfrac (ist,i))

          rad_surfair_k(i) =rad_surfair_k(i) +B3_k                                * &
            & (transmission_aux % tau_level(lev,ist,i)                              - &
            & transmission_aux % tau_surf(ist,i))                                   / &
            & (transmission_aux %od_sfrac (ist,i))

          !           B3_k=0._JPRB

          transmission_aux_k % tau_surf(ist,i)=                                     &
            & transmission_aux_k % tau_surf(ist,i)                                 + &
            & B2_k*(auxrad%surfair(i)-auxrad%air(lev,i))

          rad_air_k(lev,i)=rad_air_k(lev,i)-B2_k                              * &
            & transmission_aux % tau_surf(ist,i)

          rad_surfair_k(i)=rad_surfair_k(i)+B2_k*transmission_aux % tau_surf(ist,i)

          !           B2_k=0._JPRB

          transmission_aux_k % tau_surf(ist,i)=                                     &
            & transmission_aux_k % tau_surf(ist,i)                                 - &
            & B1_k*auxrad%air(lev,i)

          transmission_aux_k % tau_level(lev,ist,i)=                                &
            & transmission_aux_k % tau_level(lev,ist,i)                            + &
            & B1_k*auxrad%air(lev,i)

          rad_air_k(lev,i)=rad_air_k(lev,i)+B1_k                              * &
            & (transmission_aux % tau_level(lev,ist,i)                              - &
            & transmission_aux % tau_surf(ist,i))

          !           B1_k=0._JPRB

        endif
      endif
  Enddo
End do

ist=0
!-2.3 -----Near surface layer-------------------------------------------------------
!cdir nodep
Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
  !   aux     => aux_prof(    chanprof(i)%prof )
  !   aux_k   => aux_prof_k ( chanprof(i)%prof )

  ! add upward and downward parts
  lev = aux_prof % s (chanprof(i)%prof) % nearestlev_surf - 1
  If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB ) lev = lev + 1
  If ( aux_prof % s (chanprof(i)%prof) % pfraction_surf < 0.0_JPRB )then
    lev1=lev
  else
    lev1=lev+1
  endif
  lay=lev-1
  lay1=lev1-1

! assume there is no atmospheric source term for 3rd/4th stokes vector elements
  if (pol_id >= 6_jpim ) meanrad_up_k(i) = 0.0_jprb
  meanrad_up_k(i) =meanrad_up_k(i)                                               + &
    & zup_k(aux_prof % s (chanprof(i)%prof) % nearestlev_surf-1,ist,i)
    meanrad_down_k(i)    = meanrad_down_k(i)+  rad_k % reflclear(i)   * &
      & transmission_aux % tau_surf(ist,i)*transmission_aux % tau_surf(ist,i) * &
      & reflectivity(i)

    transmission_aux_k % tau_surf(ist,i)  =                                       &
      & transmission_aux_k % tau_surf(ist,i)                                   + &
      & rad_k % reflclear(i)                                                     * &
      & 2._JPRB*transmission_aux % tau_surf(ist,i)*reflectivity(i)              * &
      & auxrad_stream__meanrad_down(ist,i)

    reflectivity_k(i) = reflectivity_k(i) + rad_k % reflclear(i)                * &
      & transmission_aux % tau_surf(ist,i)*transmission_aux % tau_surf(ist,i) * &
      & auxrad_stream__meanrad_down(ist,i)

    meanrad_up_k(i) = meanrad_up_k(i) + rad_k % upclear(i)
    meanrad_up_k(i)      = meanrad_up_k(i)      + rad_k % clear(i)
    meanrad_down_k(i)    = meanrad_down_k(i)    + rad_k % clear(i)              * &
      & transmission_aux % tau_surf(ist,i) * transmission_aux % tau_surf(ist,i) * &
      & reflectivity(i)

    transmission_aux_k % tau_surf(ist,i) =                                        &
      & transmission_aux_k % tau_surf(ist,i)                                     + &
      & rad_k % clear(i)                                                           * &
      & 2._JPRB * transmission_aux % tau_surf(ist,i)*reflectivity(i)              * &
      & auxrad_stream__meanrad_down(ist,i)

    reflectivity_k(i) = reflectivity_k(i) + rad_k % clear(i)                    * &
      & transmission_aux % tau_surf(ist,i) * transmission_aux % tau_surf(ist,i) * &
      & auxrad_stream__meanrad_down(ist,i)

    !-----Scattering of the solar beam----------------------------------------------------------

    if(opts%addaerosl.or.opts%addclouds)then
      if(sun(i))then

        !--------------Downward single scattering of the solar beam-------------------------------

        if(raytracing%pathsat(lay1,prof) /=                                      &
          & raytracing%pathsun(lay1,prof))then

          if(auxrad_stream__meanrad_down_ref(ist,i)<0._jprb)then
            meanrad_down_k(i)=0._jprb
          endif
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            transmission_aux_k %tau_surf(ist,i)=                                  &
            & transmission_aux_k %tau_surf(ist,i)                               - &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac7_3(ist,i)                                    * &
            & (auxrad_stream%fac5_3(ist,i)                                   - &
            & auxrad_stream%fac4_3(ist,i))                                   * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i)**2)

          transmission_aux_k %tau_level(lev,ist,i)=                             &
            & transmission_aux_k %tau_level(lev,ist,i)                          - &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac7_3(ist,i)                                    * &
            & (auxrad_stream%fac5_3(ist,i)                                   - &
            & auxrad_stream%fac4_3(ist,i))                                   * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)**2                         * &
            & transmission_aux %tau_surf(ist,i))

          transmission_aux_k %tausun_level(lev,ist,i)=                          &
            & transmission_aux_k %tausun_level(lev,ist,i)                       + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac7_3(ist,i)                                    * &
            & (auxrad_stream%fac5_3(ist,i)                                   - &
            & auxrad_stream%fac4_3(ist,i))                                   / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac4_3(ist,i)                                   = &
            & auxrad_stream_k%fac4_3(ist,i)                                 - &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac7_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac5_3(ist,i) =                                   &
            & auxrad_stream_k%fac5_3(ist,i)                                 + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac7_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac7_3(ist,i)=                                    &
            & auxrad_stream_k%fac7_3(ist,i)                                 + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & (auxrad_stream%fac5_3(ist,i)                                   - &
            & auxrad_stream%fac4_3(ist,i))                                   * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac2_3(ist,i)=                                    &
            & auxrad_stream_k%fac2_3(ist,i)                                 + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac7_3(ist,i)                                    * &
            & (auxrad_stream%fac5_3(ist,i)                                   - &
            & auxrad_stream%fac4_3(ist,i))                                   * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac6_3(ist,i)=                                    &
            & auxrad_stream_k%fac6_3(ist,i)                                 + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac7_3(ist,i)                                    * &
            & (auxrad_stream%fac5_3(ist,i)                                   - &
            & auxrad_stream%fac4_3(ist,i))                                   * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          raytracing_k%pathsat(lay1,i)= raytracing_k%pathsat(lay1,i) + &
            & auxrad_stream_k%fac7_3(ist,i)                                 * &
            & raytracing%pathsun(lay1,prof)/ &
            & (raytracing%pathsun(lay1,prof)-raytracing%pathsat(lay1,prof))**2

          raytracing_k%pathsun(lay1,i)=raytracing_k%pathsun(lay1,i)  - &
            & auxrad_stream_k%fac7_3(ist,i)                                 * &
            & raytracing%pathsat(lay1,prof)/ &
            & (raytracing%pathsun(lay1,prof)-raytracing%pathsat(lay1,prof))**2
          endif
        else
          if(auxrad_stream__meanrad_down_ref(ist,i)<0._jprb)then
            meanrad_down_k(i)=0._jprb
          endif

          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            transmission_aux_k %tau_surf(ist,i)=                                  &
            & transmission_aux_k %tau_surf(ist,i)                               - &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac4_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          * &
            & transmission_aux % odsun_sfrac(ist,i)                              / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i)**2)

          transmission_aux_k %tau_level(lev,ist,i)=                             &
            & transmission_aux_k %tau_level(lev,ist,i)                          - &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac4_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          * &
            & transmission_aux % odsun_sfrac(ist,i)                              / &
            & (transmission_aux %tau_level(lev,ist,i)**2                         * &
            & transmission_aux %tau_surf(ist,i))

          transmission_aux_k % odsun_sfrac(ist,i)=                              &
            & transmission_aux_k % odsun_sfrac(ist,i)                           + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac4_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          transmission_aux_k %tausun_level(lev,ist,i)=                          &
            & transmission_aux_k %tausun_level(lev,ist,i)                       + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac4_3(ist,i)                                    * &
            & transmission_aux % odsun_sfrac(ist,i)                              / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac4_3(ist,i)=                                    &
            & auxrad_stream_k%fac4_3(ist,i)                                 + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          * &
            & transmission_aux % odsun_sfrac(ist,i)                              / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac2_3(ist,i)=                                    &
            & auxrad_stream_k%fac2_3(ist,i)                                 + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac6_3(ist,i)                                    * &
            & auxrad_stream%fac4_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          * &
            & transmission_aux % odsun_sfrac(ist,i)                              / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))

          auxrad_stream_k%fac6_3(ist,i)                                   = &
            & auxrad_stream_k%fac6_3(ist,i)                                 + &
            & meanrad_down_k(i)                                                   * &
            & auxrad_stream%fac2_3(ist,i)                                    * &
            & auxrad_stream%fac4_3(ist,i)                                    * &
            & transmission_aux %tausun_level(lev,ist,i)                          * &
            & transmission_aux % odsun_sfrac(ist,i)                              / &
            & (transmission_aux %tau_level(lev,ist,i)                            * &
            & transmission_aux %tau_surf(ist,i))
          endif
        endif

        !--------------Upward single scattering of the solar beam---------------------------------
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
    if (pol_id >= 6_jpim ) meanrad_up_k(i) = 0.0_jprb
        transmission_aux_k % tausun_level(lev,ist,i)=                          &
          & transmission_aux_k % tausun_level(lev,ist,i)+meanrad_up_k(i)     * &
          & auxrad_stream%fac1_3(ist,i)                                    * &
          & auxrad_stream%fac2_3(ist,i)                                    * &
          & auxrad_stream%fac3_3(ist,i)

        transmission_aux_k % tausun_surf(ist,i)=                               &
          & transmission_aux_k % tausun_surf(ist,i)     -meanrad_up_k(i)     * &
          & auxrad_stream%fac1_3(ist,i)                                    * &
          & auxrad_stream%fac2_3(ist,i)                                    * &
          & auxrad_stream%fac3_3(ist,i)

        auxrad_stream_k%fac3_3(ist,i)=                                     &
          & auxrad_stream_k%fac3_3(ist,i)                                 + &
          & meanrad_up_k(i)                                                     * &
          & auxrad_stream%fac1_3(ist,i)                                    * &
          & auxrad_stream%fac2_3(ist,i)                                    * &
          & (transmission_aux % tausun_level(lev,ist,i)                        - &
          & transmission_aux % tausun_surf(ist,i))

        auxrad_stream_k%fac2_3(ist,i)=                                     &
          & auxrad_stream_k%fac2_3(ist,i)                                 + &
          & meanrad_up_k(i)                                                     * &
          & auxrad_stream%fac1_3(ist,i)                                    * &
          & auxrad_stream%fac3_3(ist,i)                                    * &
          & (transmission_aux % tausun_level(lev,ist,i)                        - &
          & transmission_aux % tausun_surf(ist,i))

        auxrad_stream_k%fac1_3(ist,i)=                                     &
          & auxrad_stream_k%fac1_3(ist,i)                                 + &
          & meanrad_up_k(i)                                                     * &
          & auxrad_stream%fac2_3(ist,i)                                    * &
          & auxrad_stream%fac3_3(ist,i)                                    * &
          & (transmission_aux % tausun_level(lev,ist,i)                        - &
          & transmission_aux % tausun_surf(ist,i))


        transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)               = &
          & transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)            + &
          & auxrad_stream_k%fac6_3(ist,i)*coef % ss_solar_spectrum(chan)  * &
          & z4pi_r

        transmission_aux_k % od_sfrac(ist,i)                                 = &
          & transmission_aux_k % od_sfrac(ist,i)                              - &
          & auxrad_stream_k%fac5_3(ist,i)                                 * &
          & exp(-transmission_aux % od_sfrac(ist,i))

        transmission_aux_k % odsun_sfrac(ist,i)=                               &
          & transmission_aux_k % odsun_sfrac(ist,i)                           - &
          & auxrad_stream_k%fac4_3(ist,i)                                 * &
          & exp(-transmission_aux % odsun_sfrac(ist,i))

        raytracing_k%pathsat(lay,i)                                        = &
          & raytracing_k%pathsat(lay,i)+auxrad_stream_k%fac3_3(ist,i)* &
          & raytracing%pathsun(lay,prof)                                        / &
          & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

        raytracing_k%pathsun(lay,i)                                        = &
          & raytracing_k%pathsun(lay,i)-auxrad_stream_k%fac3_3(ist,i)* &
          & raytracing%pathsat(lay,prof)                                        / &
          & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

        transmission_scatt_ir_stream_k%ssa(ist,i,lay)                    = &
          & transmission_scatt_ir_stream_k%ssa(ist,i,lay)                 + &
          & auxrad_stream_k%fac2_3(ist,i)

        transmission_scatt_ir_stream_k%azphacup(ist,i,lay)               = &
          & transmission_scatt_ir_stream_k%azphacup(ist,i,lay)            + &
          & auxrad_stream_k%fac1_3(ist,i)*coef % ss_solar_spectrum(chan)  * &
          & z4pi_r
      endif
    endif    ! end are/cld

    if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.                       &
      & transmission_aux % tau_surf(ist,i)<0._JPRB)then
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up_k(i) = 0.0_jprb
      zup_k(lay,ist,i)  =zup_k(lay,ist,i)  + &
        & meanrad_up_k(i)
      zdown_k(lay,ist,i)=zdown_k(lay,ist,i)+ &
        & meanrad_down_k(i)
      rad_tmp_k(i)      = rad_tmp_k(i) + meanrad_down_k(i)                  ! cor 28/11

      meanrad_down_k(i) = 0._JPRB

      ! on peut creer une variable intermediaire pour gagner
      ! du temps rad_tmp_k * auxrad_stream__meanrad_up / (tau_prod*tau_prod)

      If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
        tau_prod = transmission_aux % tau_level(lay,ist,i)                       * &
          & transmission_aux % tau_surf(ist,i)
        meanrad_up_k(i) = meanrad_up_k(i) + rad_tmp_k(i)                        / &
          & tau_prod
        transmission_aux_k % tau_level(lev,ist,i) =                               &
          & transmission_aux_k % tau_level(lev,ist,i) - rad_tmp_k(i)             * &
          & auxrad_stream__meanrad_up(ist,i) *  transmission_aux % tau_surf(ist,i)                / &
          & (tau_prod*tau_prod)
        transmission_aux_k % tau_surf(ist,i)      =                               &
          & transmission_aux_k % tau_surf(ist,i)      - rad_tmp_k(i)             * &
          & auxrad_stream__meanrad_up(ist,i)*transmission_aux%tau_level(lev,ist,i)                / &
          & (tau_prod*tau_prod)
        rad_tmp_k(i) = 0.0_JPRB
      Else
        rad_tmp_k(i) = 0.0_JPRB
      End If

      ! on peut creer une variable intermediaire pour gagner
      ! du temps 0.5 * meanrad_up_k * ( auxrad%surfair(i) + auxrad%air(lev,i)
      ! rad_surfair_k(i) est certainement inutile car plus utilise
      rad_surfair_k(i)   = rad_surfair_k(i)   + 0.5_JPRB * meanrad_up_k(i)      * &
        & ( transmission_aux % tau_level(lev,ist,i)                                - &
        & transmission_aux % tau_surf(ist,i) )

      rad_air_k(lev,i) = rad_air_k(lev,i) + 0.5_JPRB * meanrad_up_k(i)      * &
        & ( transmission_aux % tau_level(lev,ist,i)                                - &
        & transmission_aux % tau_surf(ist,i) )

      transmission_aux_k % tau_level(lev,ist,i) =                                 &
        & transmission_aux_k % tau_level(lev,ist,i) + 0.5_JPRB * meanrad_up_k(i) * &
        & ( auxrad%surfair(i) + auxrad%air(lev,i) )

      transmission_aux_k % tau_surf(ist,i)      =                                 &
        & transmission_aux_k % tau_surf(ist,i)     - 0.5_JPRB * meanrad_up_k(i)  * &
        & ( auxrad%surfair(i) + auxrad%air(lev,i) )

      meanrad_up_k(i) = 0._JPRB

    else
      if(transmission_aux%od_sfrac(ist,i)<min_od.OR.                               &
        & ((transmission_aux % tau_level(lev,ist,i)                                 - &
        & transmission_aux % tau_surf(ist,i))<min_od))THEN
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up_k(i) = 0.0_jprb
        zup_k(lay,ist,i)=zup_k(lay,ist,i)  + &
          & meanrad_up_k(i)
        zdown_k(lay,ist,i)=                                      &
          & zdown_k(lay,ist,i)      + &
          & meanrad_down_k(i)
        rad_tmp_k(i)=rad_tmp_k(i)+meanrad_down_k(i)

        rad_tmp_k(i)     = 0.0_JPRB
        meanrad_up_k(i)  = 0.0_JPRB
        meanrad_down_k(i)= 0.0_JPRB

      else
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up_k(i) = 0.0_jprb

        zup_k(lay,ist,i)=zup_k(lay,ist,i)  + &
          & meanrad_up_k(i)
        zdown_k(lay,ist,i)=                                      &
          & zdown_k(lay,ist,i)      + &
          & meanrad_down_k(i)
        rad_tmp_k(i)=rad_tmp_k(i)+meanrad_down_k(i)

        meanrad_down_k(i)=0._jprb

        IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN
          B1_k=rad_tmp_k(i)/(transmission_aux % tau_level(lev,ist,i)     * &
            & transmission_aux % tau_surf(ist,i))
          B3_k=-rad_tmp_k(i)/(transmission_aux % tau_level(lev,ist,i)     * &
            & transmission_aux % tau_surf(ist,i))
          B2_k=rad_tmp_k(i)/(transmission_aux % tau_surf(ist,i))**2

          transmission_aux_k % tau_surf(ist,i)=                                   &
            & transmission_aux_k % tau_surf(ist,i)                                 - &
            & rad_tmp_k(i)*2*B2_3(ist,i)                         / &
            & (transmission_aux % tau_surf(ist,i))**3
          transmission_aux_k % tau_level(lev,ist,i)=                              &
            & transmission_aux_k % tau_level(lev,ist,i)                            - &
            & rad_tmp_k(i)                                                           * &
            & (B1_3(ist,i)-B3_3(ist,i))       / &
            & (transmission_aux % tau_level(lev,ist,i)**2                           * &
            & transmission_aux % tau_surf(ist,i))

          transmission_aux_k % tau_surf(ist,i)=                                   &
            & transmission_aux_k % tau_surf(ist,i)                                 - &
            & rad_tmp_k(i)                                                           * &
            & (B1_3(ist,i)-B3_3(ist,i))       / &
            & (transmission_aux % tau_level(lev,ist,i)                              * &
            & transmission_aux % tau_surf(ist,i)**2)
          rad_tmp_k(i)=0._JPRB
        ELSE
          B1_k=0.0_JPRB
          B2_k=0.0_JPRB
          B3_k=0.0_JPRB
          rad_tmp_k(i)=0._JPRB
        ENDIF

        B1_k=B1_k+meanrad_up_k(i)
        B2_k=B2_k-meanrad_up_k(i)
        B3_k=B3_k+meanrad_up_k(i)

        meanrad_up_k(i)=0._JPRB

        transmission_aux_k %od_sfrac (ist,i)=                                     &
          & transmission_aux_k %od_sfrac (ist,i)                                 - &
          & B3_k*(auxrad%surfair(i)-auxrad%air(lev,i))                           * &
          & (transmission_aux % tau_level(lev,ist,i)                              - &
          & transmission_aux % tau_surf(ist,i))                                   / &
          & (transmission_aux %od_sfrac (ist,i)**2)

        transmission_aux_k % tau_surf(ist,i)=                                     &
          & transmission_aux_k % tau_surf(ist,i)-B3_k                           * &
          & (auxrad%surfair(i)-auxrad%air(lev,i))                                 / &
          & (transmission_aux %od_sfrac (ist,i))

        transmission_aux_k % tau_level(lev,ist,i)=                                &
          & transmission_aux_k % tau_level(lev,ist,i)                            + &
          & B3_k*(auxrad%surfair(i)-auxrad%air(lev,i))                           / &
          & (transmission_aux %od_sfrac (ist,i))

        rad_air_k(lev,i)=rad_air_k(lev,i)-B3_k                              * &
          & (transmission_aux % tau_level(lev,ist,i)                              - &
          & transmission_aux % tau_surf(ist,i))                                   / &
          & (transmission_aux %od_sfrac (ist,i))

        rad_surfair_k(i) =rad_surfair_k(i) +B3_k                                * &
          & (transmission_aux % tau_level(lev,ist,i)                              - &
          & transmission_aux % tau_surf(ist,i))                                   / &
          & (transmission_aux %od_sfrac (ist,i))

        !           B3_k=0._JPRB

        transmission_aux_k % tau_surf(ist,i)=                                     &
          & transmission_aux_k % tau_surf(ist,i)                                 + &
          & B2_k*(auxrad%surfair(i)-auxrad%air(lev,i))

        rad_air_k(lev,i)=rad_air_k(lev,i)-B2_k                              * &
          & transmission_aux % tau_surf(ist,i)

        rad_surfair_k(i)=rad_surfair_k(i)+B2_k*transmission_aux % tau_surf(ist,i)

        !           B2_k=0._JPRB

        transmission_aux_k % tau_surf(ist,i)=                                     &
          & transmission_aux_k % tau_surf(ist,i)                                 - &
          & B1_k*auxrad%air(lev,i)

        transmission_aux_k % tau_level(lev,ist,i)=                                &
          & transmission_aux_k % tau_level(lev,ist,i)                            + &
          & B1_k*auxrad%air(lev,i)

        rad_air_k(lev,i)=rad_air_k(lev,i)+B1_k                              * &
          & (transmission_aux % tau_level(lev,ist,i)                              - &
          & transmission_aux % tau_surf(ist,i))

        !           B1_k=0._JPRB

      endif
    endif
End do
!---------------------------------------------------------------------------------------
!2.2 layers between standard pressure levels
!--------------------------------------------------------------------------------------
Do i = 1, nchannels
  prof=chanprof(i)%prof
  do ist=ircld%nstream(prof),1,-1
    Do lay = profiles(1) % nlayers, 2, -1
      rad_dwn_k_chan(i,lay,ist)    = 0._JPRB
      rad_up_k_chan(i,lay,ist) = 0._JPRB
      if(opts%addaerosl.OR.opts%addclouds)then
        if(sun(i))then
          if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
            zdown_k(lay,ist,i)=0._jprb
          endif
        endif
      endif
      zup_k(lay-1,ist,i) = zup_k(lay-1,ist,i)+&
        & zup_k(lay,ist,i)
      rad_up_k_chan(i,lay,ist) = rad_up_k_chan(i,lay,ist)+zup_k(lay,ist,i)
      zdown_k(lay-1,ist,i) = zdown_k(lay-1,ist,i)+&
        & zdown_k(lay,ist,i)
      rad_dwn_k_chan(i,lay,ist) = rad_dwn_k_chan(i,lay,ist)+zdown_k(lay,ist,i)
    enddo
  enddo

EndDo
ist=0
#ifdef RTTOV_ARCH_VECTOR
Do lay = profiles(1) % nlayers, 2, -1
  Do i = 1, nchannels
#else
Do i = 1, nchannels
  Do lay = profiles(1) % nlayers, 2, -1
#endif
    rad_dwn_k_chan(i,lay,ist)    = 0._JPRB
    rad_up_k_chan(i,lay,ist) = 0._JPRB
    if(opts%addaerosl.OR.opts%addclouds)then
      if(sun(i))then
        if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
          zdown_k(lay,ist,i)=0._jprb
        endif
      endif
    endif
    zup_k(lay-1,ist,i) = zup_k(lay-1,ist,i)+&
      & zup_k(lay,ist,i)
    rad_up_k_chan(i,lay,ist) = rad_up_k_chan(i,lay,ist)+zup_k(lay,ist,i)
    zdown_k(lay-1,ist,i) = zdown_k(lay-1,ist,i)+&
      & zdown_k(lay,ist,i)
    rad_dwn_k_chan(i,lay,ist) = rad_dwn_k_chan(i,lay,ist)+zdown_k(lay,ist,i)
  enddo

EndDo

Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  do ist=ircld%nstream(prof),1,-1
    Do lay = profiles(1) % nlayers, 1, -1

      levm1=lay
      lev  =lay+1

      tau_lev  =transmission_aux % tau_level(lev,ist,i)
      tau_levm1=transmission_aux % tau_level(levm1,ist,i)

        !---Scattering of the solar beam----------------------------------------------------------

        if(opts%addaerosl.OR.opts%addclouds)then
          if(sun(i))then
!           if(opts%addsolar.AND.profiles(prof)%sunzenangle>=0.0.AND. &
!                                profiles(prof)%sunzenangle<max_sol_zen)then
            fac1_2_k = 0.0_jprb
            fac2_2_k = 0.0_jprb
            fac3_2_k = 0.0_jprb
            fac4_2_k = 0.0_jprb
            fac5_2_k = 0.0_jprb
            fac6_2_k = 0.0_jprb
            fac7_2_k = 0.0_jprb

!             if(coef%ss_val_chn(chan)==1)then

            tausun_lev  =transmission_aux % tausun_level(lev,ist,i)
            tausun_levm1=transmission_aux % tausun_level(levm1,ist,i)

              !-------------------Downward single scattering of the solar beam--------------------------

              if(raytracing%pathsat(lay,prof) /=                                     &
                & raytracing%pathsun(lay,prof))then

             if(lay == 1) then
               if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
                zdown_k(lay,ist,i)=0._jprb
               endif
              endif

              if(lay == 1) then
                down_k = zdown_k(lay,ist,i)
              else
                down_k = rad_dwn_k_chan(i,lay,ist)
              endif

              if(lay == 1 .or. tau_lev>min_tau)then
                transmission_aux_k %tau_level(lev,ist,i)=                          &
                  & transmission_aux_k %tau_level(lev,ist,i)                       - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                            * &
                  & auxrad_stream%fac7_2(lay,ist,i)                            * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                           - &
                  & auxrad_stream%fac4_2(lay,ist,i))                           * &
                  & tausun_levm1                    / &
                  & (tau_levm1 * tau_lev**2)

               if(lay > 1) then
                transmission_aux_k %tau_level(levm1,ist,i)=                        &
                  & transmission_aux_k %tau_level(levm1,ist,i)                     - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1**2 * tau_lev)

                transmission_aux_k %tausun_level(levm1,ist,i)=                     &
                  & transmission_aux_k %tausun_level(levm1,ist,i)                  + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            / &
                  & (tau_levm1 * tau_lev)
               endif

                fac4_2_k=                             &
                  & fac4_2_k                          - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac5_2_k=                             &
                  & fac5_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac7_2_k=                             &
                  & fac7_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac2_2_k=                             &
                  & fac2_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac6_2_k=                             &
                  & fac6_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)


                raytracing_k%pathsat(lay,i)=raytracing_k%pathsat(lay,i)   + &
                  & fac7_2_k                          * &
                  & raytracing%pathsun(lay,prof)                                     / &
                  & (raytracing%pathsun(lay,prof)-raytracing%pathsat(lay,prof))**2

                raytracing_k%pathsun(lay,i)=raytracing_k%pathsun(lay,i)   - &
                  & fac7_2_k                          * &
                  & raytracing%pathsat(lay,prof)                                     / &
                  & (raytracing%pathsun(lay,prof)-raytracing%pathsat(lay,prof))**2
               else
                  rad_dwn_k_chan(i,lay,ist) = 0._JPRB
               endif  ! min_tau

              else   ! if raytracing

              if(lay == 1) then
               if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
                 zdown_k(lay,ist,i)=0._jprb
               endif
              endif

              if(lay == 1) then
                down_k = zdown_k(lay,ist,i)
              else
                down_k = rad_dwn_k_chan(i,lay,ist)
              endif

              if(lay==1 .or. tau_lev>min_tau)then

                transmission_aux_k %tau_level(lev,ist,i)=                          &
                  & transmission_aux_k %tau_level(lev,ist,i)                       - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev**2)

               if(lay > 1) then
                transmission_aux_k %tau_level(levm1,ist,i)=                        &
                  & transmission_aux_k %tau_level(levm1,ist,i)                     - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1**2 * tau_lev)
               endif

                transmission_aux_k % odsun_singlelayer(lay,ist,i)                = &
                  & transmission_aux_k % odsun_singlelayer(lay,ist,i)              + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

               if(lay > 1) then
                transmission_aux_k %tausun_level(levm1,ist,i)                    = &
                  & transmission_aux_k %tausun_level(levm1,ist,i)                  + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)
               endif

                fac4_2_k                            = &
                  & fac4_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)

                fac2_2_k                            = &
                  & fac2_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)

                fac6_2_k                            = &
                  & fac6_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)
                else
                  rad_dwn_k_chan(i,lay,ist) = 0._JPRB
                endif
              endif

              !----------------Upward single scattering of the solar beam-------------------------------

              if(lay == 1) then
                up_k = zup_k(lay,ist,i)
              else
                up_k = rad_up_k_chan(i,lay,ist)
              endif

              fac1_2_k=                               &
                & fac1_2_k                      + &
                & up_k                   * &
                & auxrad_stream%fac2_2(lay,ist,i)                         * &
                & auxrad_stream%fac3_2(lay,ist,i)                         * &
                & (tausun_levm1 - tausun_lev)

              fac2_2_k=                               &
                & fac2_2_k                      + &
                & up_k                   * &
                & auxrad_stream%fac1_2(lay,ist,i)                         * &
                & auxrad_stream%fac3_2(lay,ist,i)                         * &
                & (tausun_levm1 - tausun_lev)

              fac3_2_k=                               &
                & fac3_2_k                      + &
                & up_k                   * &
                & auxrad_stream%fac1_2(lay,ist,i)                         * &
                & auxrad_stream%fac2_2(lay,ist,i)                         * &
                & (tausun_levm1 - tausun_lev)

              if(lay > 1) then
               transmission_aux_k % tausun_level(levm1,ist,i)=                      &
                 & transmission_aux_k % tausun_level(levm1,ist,i)             + &
                 & up_k                   * &
                 & auxrad_stream%fac1_2(lay,ist,i)                         * &
                 & auxrad_stream%fac2_2(lay,ist,i)                         * &
                 & auxrad_stream%fac3_2(lay,ist,i)
              endif

              transmission_aux_k % tausun_level(lev,ist,i)=                        &
                & transmission_aux_k % tausun_level(lev,ist,i)               - &
                & up_k                   * &
                & auxrad_stream%fac1_2(lay,ist,i)                         * &
                & auxrad_stream%fac2_2(lay,ist,i)                         * &
                & auxrad_stream%fac3_2(lay,ist,i)

              transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)             = &
                & transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)     + &
                & fac6_2_k                      * &
                & coef % ss_solar_spectrum(chan)*z4pi_r

              transmission_aux_k % od_singlelayer(lay,ist,i)                     = &
                & transmission_aux_k % od_singlelayer(lay,ist,i)             - &
                & fac5_2_k                      * &
                & exp(-transmission_aux % od_singlelayer(lay,ist,i))


              transmission_aux_k % odsun_singlelayer(lay,ist,i)                  = &
                & transmission_aux_k % odsun_singlelayer(lay,ist,i)          - &
                & fac4_2_k                      * &
                & exp(-transmission_aux % odsun_singlelayer(lay,ist,i))

              raytracing_k%pathsat(lay,i)                                      = &
                & raytracing_k%pathsat(lay,i)                              + &
                & fac3_2_k                      * &
                & raytracing%pathsun(lay,prof)                                 / &
                & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

              raytracing_k%pathsun(lay,i)=raytracing_k%pathsun(lay,i)     - &
                & fac3_2_k                      * &
                & raytracing%pathsat(lay,prof)                                 / &
                & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

              transmission_scatt_ir_stream_k%ssa(ist,i,lay)                  = &
                & transmission_scatt_ir_stream_k%ssa(ist,i,lay)          + &
                & fac2_2_k

              transmission_scatt_ir_stream_k%azphacup(ist,i,lay)             = &
                & transmission_scatt_ir_stream_k%azphacup(ist,i,lay)     + &
                & fac1_2_k                      * &
                & coef % ss_solar_spectrum(chan)*z4pi_r

!             endiF
          endif
        endif     ! end aer/cld

       if(tau_levm1>=0.and. tau_lev<0) then

          auxrad_stream__meanrad_up_2d(ist,i,lay) = 0.5_JPRB * ( auxrad%air(lev,i)   + &
            & auxrad%air(levm1,i) ) * &
            & ( tau_levm1 - tau_lev )

          If ( tau_lev > min_tau ) Then
            ! on peut creer une variable intermediaire pour gagner
            ! du temps rad_tmp_k * meanrad_up / (tau_prod*tau_prod)
            tau_prod = tau_lev * tau_levm1
            rad_up_k_chan(i,lay,ist)  =rad_up_k_chan(i,lay,ist)   + rad_dwn_k_chan(i,lay,ist) / &
              & tau_prod
            transmission_aux_k % tau_level(lev,ist,i)   =                              &
              & transmission_aux_k % tau_level(lev,ist,i)   - rad_dwn_k_chan(i,lay,ist)   * &
              & tau_levm1 * auxrad_stream__meanrad_up_2d(ist,i,lay)      / &
              & (tau_prod*tau_prod)
            transmission_aux_k % tau_level(levm1,ist,i) =                              &
              & transmission_aux_k % tau_level(levm1,ist,i) - rad_dwn_k_chan(i,lay,ist)   * &
              & tau_lev * auxrad_stream__meanrad_up_2d(ist,i,lay)        / &
              & (tau_prod*tau_prod)
            rad_dwn_k_chan(i,lay,ist) = 0._JPRB
          Else
            rad_dwn_k_chan(i,lay,ist) = 0._JPRB
          End If

          rad_air_k(lev,i)   = rad_air_k(lev,i)   +rad_up_k_chan(i,lay,ist)        * &
            & 0.5_JPRB * ( tau_levm1 - tau_lev )
          rad_air_k(levm1,i) = rad_air_k(levm1,i) +rad_up_k_chan(i,lay,ist)        * &
            & 0.5_JPRB * ( tau_levm1 - tau_lev )
          transmission_aux_k % tau_level(levm1,ist,i) =                                 &
            & transmission_aux_k % tau_level(levm1,ist,i) +rad_up_k_chan(i,lay,ist) * &
            & 0.5_JPRB * ( auxrad%air(lev,i) + auxrad%air(levm1,i) )
          transmission_aux_k % tau_level(lev,ist,i)   =                                 &
            & transmission_aux_k % tau_level(lev,ist,i)  -rad_up_k_chan(i,lay,ist)  * &
            & 0.5_JPRB * ( auxrad%air(lev,i) + auxrad%air(levm1,i) )

        else
          if(transmission_aux %od_singlelayer(lay,ist,i)<min_od.OR.                      &
            & (tau_levm1 - tau_lev)<min_od)THEN

            rad_dwn_k_chan(i,lay,ist)= 0.0_JPRB

            rad_up_k_chan(i,lay,ist)= 0._JPRB

            if(lay == 1) then
              zup_k(lay,ist,i)   =0._JPRB
              zdown_k(lay,ist,i) =0._JPRB
            endif

          else

            If ( tau_lev > min_tau ) Then

              od_singlelayer_r=1.0_JPRB/transmission_aux %od_singlelayer(lay,ist,i)
              dtau_lay = (tau_levm1 - tau_lev )
              daux_lay = (auxrad%air(lev,i)-auxrad%air(levm1,i))
              B1_2 = auxrad%air(levm1,i) * dtau_lay
              B2_2 = daux_lay * tau_lev
              B3_2 = daux_lay * dtau_lay * od_singlelayer_r

              if(lay == 1) then
                rad_dwn_k_chan(i,lay,ist) = zdown_k(lay,ist,i)
                zdown_k(lay,ist,i) = 0._JPRB
              endif

              transmission_aux_k % tau_level(levm1,ist,i)=                              &
                & transmission_aux_k % tau_level(levm1,ist,i)-rad_dwn_k_chan(i,lay,ist)      * &
                & (B1_2-B3_2)/ &
                & (tau_lev * tau_levm1**2)

              transmission_aux_k % tau_level(lev,ist,i)=                                &
                & transmission_aux_k % tau_level(lev,ist,i)-rad_dwn_k_chan(i,lay,ist)        * &
                & (B1_2-B3_2)/ &
                & (tau_lev**2 * tau_levm1)

              transmission_aux_k % tau_level(lev,ist,i) =                               &
                & transmission_aux_k % tau_level(lev,ist,i) -rad_dwn_k_chan(i,lay,ist)*2     * &
                & B2_2                                      / &
                & (tau_lev**3)

              B2_k=rad_dwn_k_chan(i,lay,ist)/(tau_lev)**2
              B3_k=-rad_dwn_k_chan(i,lay,ist)                                           / &
                & (tau_levm1 * tau_lev)
              B1_k=rad_dwn_k_chan(i,lay,ist)                                           / &
                & (tau_levm1 * tau_lev)
              rad_dwn_k_chan(i,lay,ist) = 0._JPRB

            else
              B1_k=0.0_JPRB
              B2_k=0.0_JPRB
              B3_k=0.0_JPRB
              rad_dwn_k_chan(i,lay,ist) = 0._JPRB
            endif

            if (lay ==1) then
              rad_up_k_chan(i,lay,ist)=zup_k(lay,ist,i)
              zup_k(lay,ist,i)=0._JPRB
            endif

            B1_k=B1_k+rad_up_k_chan(i,lay,ist)
            B2_k=B2_k-rad_up_k_chan(i,lay,ist)
            B3_k=B3_k+rad_up_k_chan(i,lay,ist)
            rad_up_k_chan(i,lay,ist)=0._JPRB

            transmission_aux_k %od_singlelayer(lay,ist,i)=                              &
              & transmission_aux_k %od_singlelayer(lay,ist,i)                             - &
              & B3_k*(auxrad%air(lev,I)-auxrad%air(levm1,i))                            * &
              & (tau_levm1 - tau_lev)/ &
              & (transmission_aux %od_singlelayer(lay,ist,i)**2)

            transmission_aux_k % tau_level(lev,ist,i)=                                  &
              & transmission_aux_k % tau_level(lev,ist,i)-B3_k                       * &
              & (auxrad%air(lev,I)-auxrad%air(levm1,I))                              / &
              & (transmission_aux %od_singlelayer(lay,ist,i))

            transmission_aux_k % tau_level(levm1,ist,i)=                                &
              & transmission_aux_k % tau_level(levm1,ist,i)+B3_k                     * &
              & (auxrad%air(lev,I)-auxrad%air(levm1,I))                             / &
              & (transmission_aux %od_singlelayer(lay,ist,i))

            rad_air_k(levm1,i)=rad_air_k(levm1,i)-B3_k                            * &
              & (tau_levm1 - tau_lev)                              / &
              & (transmission_aux %od_singlelayer(lay,ist,i))

            rad_air_k(lev,i)=rad_air_k(lev,i)+B3_k                                * &
              & (tau_levm1 - tau_lev)                              / &
              & (transmission_aux %od_singlelayer(lay,ist,i))
            !         B3_k=0._JPRB
            transmission_aux_k % tau_level(lev,ist,i)=                                  &
              & transmission_aux_k % tau_level(lev,ist,i)                + &
              & B2_k*(auxrad%air(lev,I)-auxrad%air(levm1,I))

            rad_air_k(levm1,i)=rad_air_k(levm1,i)                                  - &
              & B2_k*tau_lev

            rad_air_k(lev,i)=rad_air_k(lev,i)                                      + &
              & B2_k*transmission_aux % tau_level(lev,ist,i)
            !         B2_k=0._JPRB

            transmission_aux_k % tau_level(lev,ist,i)=                                  &
              & transmission_aux_k % tau_level(lev,ist,i)-B1_k*auxrad%air(levm1,I)

            transmission_aux_k % tau_level(levm1,ist,i)=                                &
              & transmission_aux_k % tau_level(levm1,ist,i)+B1_k*auxrad%air(levm1,I)

            rad_air_k(levm1,i)=rad_air_k(levm1,i)                        + &
              & B1_k*(tau_levm1 - tau_lev)
            !         B1_k=0._JPRB
          endif
        endif
    Enddo
  End Do
End Do

ist=0
#ifdef RTTOV_ARCH_VECTOR
Do lay = profiles(1) % nlayers, 1, -1
!cdir nodep
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    chan=chanprof(i)%chan
#else
Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  Do lay = profiles(1) % nlayers, 1, -1
#endif

    levm1=lay
    lev  =lay+1

    tau_lev  =transmission_aux % tau_level(lev,ist,i)
    tau_levm1=transmission_aux % tau_level(levm1,ist,i)

      !---Scattering of the solar beam----------------------------------------------------------

        if(opts%addaerosl.OR.opts%addclouds)then
          if(sun(i))then
!           if(opts%addsolar.AND.profiles(prof)%sunzenangle>=0.0.AND. &
!                                profiles(prof)%sunzenangle<max_sol_zen)then
            fac1_2_k = 0.0_jprb
            fac2_2_k = 0.0_jprb
            fac3_2_k = 0.0_jprb
            fac4_2_k = 0.0_jprb
            fac5_2_k = 0.0_jprb
            fac6_2_k = 0.0_jprb
            fac7_2_k = 0.0_jprb

!             if(coef%ss_val_chn(chan)==1)then

              tausun_lev  =transmission_aux % tausun_level(lev,ist,i)
              tausun_levm1=transmission_aux % tausun_level(levm1,ist,i)

              !-------------------Downward single scattering of the solar beam--------------------------

              if(raytracing%pathsat(lay,prof) /=                                     &
                & raytracing%pathsun(lay,prof))then

             if(lay == 1) then
               if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
                zdown_k(lay,ist,i)=0._jprb
               endif
              endif

              if(lay == 1) then
                down_k = zdown_k(lay,ist,i)
              else
                down_k = rad_dwn_k_chan(i,lay,ist)
              endif

              if(lay == 1 .or. tau_lev>min_tau)then
                transmission_aux_k %tau_level(lev,ist,i)=                          &
                  & transmission_aux_k %tau_level(lev,ist,i)                       - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                            * &
                  & auxrad_stream%fac7_2(lay,ist,i)                            * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                           - &
                  & auxrad_stream%fac4_2(lay,ist,i))                           * &
                  & tausun_levm1                    / &
                  & (tau_levm1 * tau_lev**2)

               if(lay > 1) then
                transmission_aux_k %tau_level(levm1,ist,i)=                        &
                  & transmission_aux_k %tau_level(levm1,ist,i)                     - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1**2 * tau_lev)

                transmission_aux_k %tausun_level(levm1,ist,i)=                     &
                  & transmission_aux_k %tausun_level(levm1,ist,i)                  + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            / &
                  & (tau_levm1 * tau_lev)
               endif

                fac4_2_k=                             &
                  & fac4_2_k                          - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac5_2_k=                             &
                  & fac5_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac7_2_k=                             &
                  & fac7_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac2_2_k=                             &
                  & fac2_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

                fac6_2_k=                             &
                  & fac6_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac7_2(lay,ist,i)                             * &
                  & (auxrad_stream%fac5_2(lay,ist,i)                            - &
                  & auxrad_stream%fac4_2(lay,ist,i))                            * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)


                raytracing_k%pathsat(lay,i)=raytracing_k%pathsat(lay,i)   + &
                  & fac7_2_k                          * &
                  & raytracing%pathsun(lay,prof)                                     / &
                  & (raytracing%pathsun(lay,prof)-raytracing%pathsat(lay,prof))**2

                raytracing_k%pathsun(lay,i)=raytracing_k%pathsun(lay,i)   - &
                  & fac7_2_k                          * &
                  & raytracing%pathsat(lay,prof)                                     / &
                  & (raytracing%pathsun(lay,prof)-raytracing%pathsat(lay,prof))**2
               else
                  rad_dwn_k_chan(i,lay,ist) = 0._JPRB
               endif  ! min_tau

              else   ! if raytracing

              if(lay == 1) then
               if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
                 zdown_k(lay,ist,i)=0._jprb
               endif
              endif

              if(lay == 1) then
                down_k = zdown_k(lay,ist,i)
              else
                down_k = rad_dwn_k_chan(i,lay,ist)
              endif

              if(lay==1 .or. tau_lev>min_tau)then

                transmission_aux_k %tau_level(lev,ist,i)=                          &
                  & transmission_aux_k %tau_level(lev,ist,i)                       - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev**2)

               if(lay > 1) then
                transmission_aux_k %tau_level(levm1,ist,i)=                        &
                  & transmission_aux_k %tau_level(levm1,ist,i)                     - &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1**2 * tau_lev)
               endif

                transmission_aux_k % odsun_singlelayer(lay,ist,i)                = &
                  & transmission_aux_k % odsun_singlelayer(lay,ist,i)              + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     / &
                  & (tau_levm1 * tau_lev)

               if(lay > 1) then
                transmission_aux_k %tausun_level(levm1,ist,i)                    = &
                  & transmission_aux_k %tausun_level(levm1,ist,i)                  + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)
               endif

                fac4_2_k                            = &
                  & fac4_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)

                fac2_2_k                            = &
                  & fac2_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac6_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)

                fac6_2_k                            = &
                  & fac6_2_k                          + &
                  & down_k                            * &
                  & auxrad_stream%fac2_2(lay,ist,i)                             * &
                  & auxrad_stream%fac4_2(lay,ist,i)                             * &
                  & tausun_levm1                     * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)                 / &
                  & (tau_levm1 * tau_lev)
                else
                  rad_dwn_k_chan(i,lay,ist) = 0._JPRB
                endif
              endif

              !----------------Upward single scattering of the solar beam-------------------------------

              if(lay == 1) then
                up_k = zup_k(lay,ist,i)
              else
                up_k = rad_up_k_chan(i,lay,ist)
              endif

              fac1_2_k=                               &
                & fac1_2_k                      + &
                & up_k                   * &
                & auxrad_stream%fac2_2(lay,ist,i)                         * &
                & auxrad_stream%fac3_2(lay,ist,i)                         * &
                & (tausun_levm1 - tausun_lev)

              fac2_2_k=                               &
                & fac2_2_k                      + &
                & up_k                   * &
                & auxrad_stream%fac1_2(lay,ist,i)                         * &
                & auxrad_stream%fac3_2(lay,ist,i)                         * &
                & (tausun_levm1 - tausun_lev)

              fac3_2_k=                               &
                & fac3_2_k                      + &
                & up_k                   * &
                & auxrad_stream%fac1_2(lay,ist,i)                         * &
                & auxrad_stream%fac2_2(lay,ist,i)                         * &
                & (tausun_levm1 - tausun_lev)

              if(lay > 1) then
               transmission_aux_k % tausun_level(levm1,ist,i)=                      &
                 & transmission_aux_k % tausun_level(levm1,ist,i)             + &
                 & up_k                   * &
                 & auxrad_stream%fac1_2(lay,ist,i)                         * &
                 & auxrad_stream%fac2_2(lay,ist,i)                         * &
                 & auxrad_stream%fac3_2(lay,ist,i)
              endif

              transmission_aux_k % tausun_level(lev,ist,i)=                        &
                & transmission_aux_k % tausun_level(lev,ist,i)               - &
                & up_k                   * &
                & auxrad_stream%fac1_2(lay,ist,i)                         * &
                & auxrad_stream%fac2_2(lay,ist,i)                         * &
                & auxrad_stream%fac3_2(lay,ist,i)

              transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)             = &
                & transmission_scatt_ir_stream_k%azphacdo(ist,i,lay)     + &
                & fac6_2_k                      * &
                & coef % ss_solar_spectrum(chan)*z4pi_r

              transmission_aux_k % od_singlelayer(lay,ist,i)                     = &
                & transmission_aux_k % od_singlelayer(lay,ist,i)             - &
                & fac5_2_k                      * &
                & exp(-transmission_aux % od_singlelayer(lay,ist,i))


              transmission_aux_k % odsun_singlelayer(lay,ist,i)                  = &
                & transmission_aux_k % odsun_singlelayer(lay,ist,i)          - &
                & fac4_2_k                      * &
                & exp(-transmission_aux % odsun_singlelayer(lay,ist,i))

              raytracing_k%pathsat(lay,i)                                      = &
                & raytracing_k%pathsat(lay,i)                              + &
                & fac3_2_k                      * &
                & raytracing%pathsun(lay,prof)                                 / &
                & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

              raytracing_k%pathsun(lay,i)=raytracing_k%pathsun(lay,i)     - &
                & fac3_2_k                      * &
                & raytracing%pathsat(lay,prof)                                 / &
                & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

              transmission_scatt_ir_stream_k%ssa(ist,i,lay)                  = &
                & transmission_scatt_ir_stream_k%ssa(ist,i,lay)          + &
                & fac2_2_k

              transmission_scatt_ir_stream_k%azphacup(ist,i,lay)             = &
                & transmission_scatt_ir_stream_k%azphacup(ist,i,lay)     + &
                & fac1_2_k                      * &
                & coef % ss_solar_spectrum(chan)*z4pi_r

!             endiF
          endif
        endif     ! end aer/cld

       if(tau_levm1>=0.and. tau_lev<0) then

          auxrad_stream__meanrad_up_2d(ist,i,lay) = 0.5_JPRB * ( auxrad%air(lev,i)   + &
            & auxrad%air(levm1,i) ) * &
            & ( tau_levm1 - tau_lev )

          If ( tau_lev > min_tau ) Then
            ! on peut creer une variable intermediaire pour gagner
            ! du temps rad_tmp_k * meanrad_up / (tau_prod*tau_prod)
            tau_prod = tau_lev * tau_levm1
            rad_up_k_chan(i,lay,ist)  =rad_up_k_chan(i,lay,ist)   + rad_dwn_k_chan(i,lay,ist) / &
              & tau_prod
            transmission_aux_k % tau_level(lev,ist,i)   =                              &
              & transmission_aux_k % tau_level(lev,ist,i)   - rad_dwn_k_chan(i,lay,ist)   * &
              & tau_levm1 * auxrad_stream__meanrad_up_2d(ist,i,lay)      / &
              & (tau_prod*tau_prod)
            transmission_aux_k % tau_level(levm1,ist,i) =                              &
              & transmission_aux_k % tau_level(levm1,ist,i) - rad_dwn_k_chan(i,lay,ist)   * &
              & tau_lev * auxrad_stream__meanrad_up_2d(ist,i,lay)        / &
              & (tau_prod*tau_prod)
            rad_dwn_k_chan(i,lay,ist) = 0._JPRB
          Else
            rad_dwn_k_chan(i,lay,ist) = 0._JPRB
          End If

          rad_air_k(lev,i)   = rad_air_k(lev,i)   +rad_up_k_chan(i,lay,ist)        * &
            & 0.5_JPRB * ( tau_levm1 - tau_lev )
          rad_air_k(levm1,i) = rad_air_k(levm1,i) +rad_up_k_chan(i,lay,ist)        * &
            & 0.5_JPRB * ( tau_levm1 - tau_lev )
          transmission_aux_k % tau_level(levm1,ist,i) =                                 &
            & transmission_aux_k % tau_level(levm1,ist,i) +rad_up_k_chan(i,lay,ist) * &
            & 0.5_JPRB * ( auxrad%air(lev,i) + auxrad%air(levm1,i) )
          transmission_aux_k % tau_level(lev,ist,i)   =                                 &
            & transmission_aux_k % tau_level(lev,ist,i)  -rad_up_k_chan(i,lay,ist)  * &
            & 0.5_JPRB * ( auxrad%air(lev,i) + auxrad%air(levm1,i) )

        else
          if(transmission_aux %od_singlelayer(lay,ist,i)<min_od.OR.                      &
            & (tau_levm1 - tau_lev)<min_od)THEN

            rad_dwn_k_chan(i,lay,ist)= 0.0_JPRB

            rad_up_k_chan(i,lay,ist)= 0._JPRB

            if(lay == 1) then
              zup_k(lay,ist,i)   =0._JPRB
              zdown_k(lay,ist,i) =0._JPRB
            endif

          else

            If ( tau_lev > min_tau ) Then

              od_singlelayer_r=1.0_JPRB/transmission_aux %od_singlelayer(lay,ist,i)
              dtau_lay = (tau_levm1 - tau_lev )
              daux_lay = (auxrad%air(lev,i)-auxrad%air(levm1,i))
              B1_2 = auxrad%air(levm1,i) * dtau_lay
              B2_2 = daux_lay * tau_lev
              B3_2 = daux_lay * dtau_lay * od_singlelayer_r

              if(lay == 1) then
                rad_dwn_k_chan(i,lay,ist) = zdown_k(lay,ist,i)
                zdown_k(lay,ist,i) = 0._JPRB
              endif

              transmission_aux_k % tau_level(levm1,ist,i)=                              &
                & transmission_aux_k % tau_level(levm1,ist,i)-rad_dwn_k_chan(i,lay,ist)      * &
                & (B1_2-B3_2)/ &
                & (tau_lev * tau_levm1**2)

              transmission_aux_k % tau_level(lev,ist,i)=                                &
                & transmission_aux_k % tau_level(lev,ist,i)-rad_dwn_k_chan(i,lay,ist)        * &
                & (B1_2-B3_2)/ &
                & (tau_lev**2 * tau_levm1)

              transmission_aux_k % tau_level(lev,ist,i) =                               &
                & transmission_aux_k % tau_level(lev,ist,i) -rad_dwn_k_chan(i,lay,ist)*2     * &
                & B2_2                                      / &
                & (tau_lev**3)

              B2_k=rad_dwn_k_chan(i,lay,ist)/(tau_lev)**2
              B3_k=-rad_dwn_k_chan(i,lay,ist)                                           / &
                & (tau_levm1 * tau_lev)
              B1_k=rad_dwn_k_chan(i,lay,ist)                                           / &
                & (tau_levm1 * tau_lev)
              rad_dwn_k_chan(i,lay,ist) = 0._JPRB

            else
              B1_k=0.0_JPRB
              B2_k=0.0_JPRB
              B3_k=0.0_JPRB
              rad_dwn_k_chan(i,lay,ist) = 0._JPRB
            endif

            if (lay ==1) then
              rad_up_k_chan(i,lay,ist)=zup_k(lay,ist,i)
              zup_k(lay,ist,i)=0._JPRB
            endif

            B1_k=B1_k+rad_up_k_chan(i,lay,ist)
            B2_k=B2_k-rad_up_k_chan(i,lay,ist)
            B3_k=B3_k+rad_up_k_chan(i,lay,ist)
            rad_up_k_chan(i,lay,ist)=0._JPRB

            transmission_aux_k %od_singlelayer(lay,ist,i)=                              &
              & transmission_aux_k %od_singlelayer(lay,ist,i)                             - &
              & B3_k*(auxrad%air(lev,I)-auxrad%air(levm1,i))                            * &
              & (tau_levm1 - tau_lev)/ &
              & (transmission_aux %od_singlelayer(lay,ist,i)**2)

            transmission_aux_k % tau_level(lev,ist,i)=                                  &
              & transmission_aux_k % tau_level(lev,ist,i)-B3_k                       * &
              & (auxrad%air(lev,I)-auxrad%air(levm1,I))                              / &
              & (transmission_aux %od_singlelayer(lay,ist,i))

            transmission_aux_k % tau_level(levm1,ist,i)=                                &
              & transmission_aux_k % tau_level(levm1,ist,i)+B3_k                     * &
              & (auxrad%air(lev,I)-auxrad%air(levm1,I))                             / &
              & (transmission_aux %od_singlelayer(lay,ist,i))

            rad_air_k(levm1,i)=rad_air_k(levm1,i)-B3_k                            * &
              & (tau_levm1 - tau_lev)                              / &
              & (transmission_aux %od_singlelayer(lay,ist,i))

            rad_air_k(lev,i)=rad_air_k(lev,i)+B3_k                                * &
              & (tau_levm1 - tau_lev)                              / &
              & (transmission_aux %od_singlelayer(lay,ist,i))
            !         B3_k=0._JPRB
            transmission_aux_k % tau_level(lev,ist,i)=                                  &
              & transmission_aux_k % tau_level(lev,ist,i)                + &
              & B2_k*(auxrad%air(lev,I)-auxrad%air(levm1,I))

            rad_air_k(levm1,i)=rad_air_k(levm1,i)                                  - &
              & B2_k*tau_lev

            rad_air_k(lev,i)=rad_air_k(lev,i)                                      + &
              & B2_k*transmission_aux % tau_level(lev,ist,i)
            !         B2_k=0._JPRB

            transmission_aux_k % tau_level(lev,ist,i)=                                  &
              & transmission_aux_k % tau_level(lev,ist,i)-B1_k*auxrad%air(levm1,I)

            transmission_aux_k % tau_level(levm1,ist,i)=                                &
              & transmission_aux_k % tau_level(levm1,ist,i)+B1_k*auxrad%air(levm1,I)

            rad_air_k(levm1,i)=rad_air_k(levm1,i)                        + &
              & B1_k*(tau_levm1 - tau_lev)
            !         B1_k=0._JPRB
          endif
        endif
  Enddo
End Do

rad_k%clear(:)=0._jprb
rad_k%cloudy(:)=0._jprb
auxrad_stream_k%cloudy=0._jprb
!
Call rttov_calcrad_k( &
  & chanprof,         &! in
  & profiles,         &! in
  & profiles_k,      &! inout
  & coef,             &! in
  & auxrad%skin,      &! in
  & auxrad%surfair,   &! in
  & auxrad%air,     &! in
  & rad_skin_k,      &! in
  & rad_surfair_k,   &! in
  & rad_air_k    )  ! in
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_K',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_integrate_k
