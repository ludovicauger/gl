!OPTION! -pvctl noifopt
Subroutine rttov_integrate_ad( &
 & addcosmic,     &! in
 & addaerosl,     &
 & addclouds,     &
 & switchrad,     &! in
 & nchannels,     &! in
 & nprofiles,     &! in
 & nstreams ,     &! in
 & angles,        &! in
 & channels,      &! in
 & lprofiles,     &! in
 & emissivity,    &! in
 & emissivity_ad,    &! inout
 & reflectivity,     &! in
 & reflectivity_ad,  &! inout
 & fresnrefl   ,     &! in
 & fresnrefl_ad   ,  &! inout
 & sunglint,         &
 & sunglint_ad,      &
 & transmission,     &! in
 & transmission_ad,  &! inout
 & transmission_scatt_ir_stream,&
 & transmission_scatt_ir_stream_ad,&
 & profiles,         &! in
 & profiles_ad,      &! inout
 & aux_prof,         &! in
 & aux_prof_ad,      &! inout
 & coef,             &! in
 & raytracing,       &! in
 & raytracing_ad,    &! in
 & ircld,            &! in
 & ircld_ad,         &! in
 & rad ,             &! in
 & auxrad ,          &! in
 & auxrad_stream,    &! in
 & auxrad_stream_ad, &! in
 & rad_ad           ) ! inout 
!
! Description:
! To perform AD of integration of radiative transfer equation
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
!  1.9     02/01/2007   Corrected some bugs in the old code (R Saunders) 
!  1.10    08/02/2007   Removed polarisation indeces (R Saunders)
!  1.11    11/03/2007   Reintroduced overcast radiance (R Saunders)
!  1.12    27/11/2007   Optimised for IBM/NEC (D Salmond)
!  1.13    17/11/2007   Allowed adjoint/K sensitivity to clear BT/radiance (A Geer)
!  1.14    21/12/2007   Added polarimetric option (R. Saunders)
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
! transmission_ad % tau_surf        |
! transmission_ad % tau_layer       |
! emissivity_ad                     |
! reflectivity_ad                   | initialised before calling
! profiles_ad                       |
! aux_prof_ad                       |

Use rttov_const, only :   &
 & sensor_id_po,   &
 & surftype_land  ,   &
 & surftype_sea   ,   &
 & deg2rad        ,   &
 & pi             ,   &
 & rt8_mode       ,   &
 & min_tau        ,   &
 & min_od
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

Use rttov_types, Only : &
 & geometry_Type  ,&
 & rttov_coef     ,&
 & profile_Type   ,&
 & profile_aux    ,&
 & transmission_type, &
 & transmission_scatt_ir_type , &
 & sunglint_type , &
 & radiance_Type  ,&
 & ircld_type                 , &
 & raytracing_type            , &
 & radiance_aux 

Use parkind1, Only : jpim     ,jprb
Implicit None


!subroutine arguments:
Logical,             Intent(in)    :: addcosmic
Logical,             Intent(in)    :: addaerosl
Logical,             Intent(in)    :: addclouds
Logical,             Intent(in)    :: switchrad  ! true if input is BT
Integer(Kind=jpim),  Intent(in)    :: nchannels
Integer(Kind=jpim),  Intent(in)    :: nprofiles
Integer(Kind=jpim),  Intent(in)    :: nstreams                ! 
Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
Real(Kind=jprb),     Intent(in)    :: emissivity(nchannels)
Real(Kind=jprb),     Intent(in)    :: reflectivity(nchannels)
Real(Kind=jprb),     Intent(in)    :: fresnrefl(nchannels)
Type(geometry_Type), Intent(in)    :: angles(nprofiles)  ! geometry angles
Type(rttov_coef),    Intent(in)    :: coef
Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles)
Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof(nprofiles)
Type(transmission_Type), Intent(in):: transmission
type(transmission_scatt_ir_type) ,intent(in):: transmission_scatt_ir_stream
Type(ircld_type)                 ,intent(in):: ircld
Type(raytracing_type)            ,intent(in):: raytracing
Type(sunglint_type),  Intent(in)   :: sunglint(nprofiles)
Type(sunglint_type),  Intent(inout):: sunglint_ad(nprofiles)
Type(radiance_Type), Intent(in)    :: rad
Type(radiance_aux),  Intent(in)    :: auxrad
Type(radiance_aux),  Intent(inout) :: auxrad_stream
Type(radiance_aux),  Intent(inout) :: auxrad_stream_ad
Real(Kind=jprb),                Intent(inout)  :: emissivity_ad(nchannels)
Real(Kind=jprb),                Intent(inout)  :: reflectivity_ad(nchannels)
Real(Kind=jprb),                Intent(inout)  :: fresnrefl_ad(nchannels)
Type(profile_Type),  Intent(inout) ,Target   :: profiles_ad(nprofiles)
Type(profile_aux) ,  Intent(inout) ,Target   :: aux_prof_ad(nprofiles)
Type(transmission_Type), Intent(inout) :: transmission_ad
type(transmission_scatt_ir_type) ,intent(inout)      :: transmission_scatt_ir_stream_ad
Type(ircld_type)                 ,intent(inout)      :: ircld_ad
Type(raytracing_type)            ,intent(inout)      :: raytracing_ad
Type(radiance_Type), Intent(inout)  :: rad_ad

!INTF

#include "rttov_calcbt_ad.h"
#include "rttov_calcrad_ad.h"

!local variables:
Real(Kind=jprb) :: cfraction(nchannels)
Real(Kind=jprb) :: cfraction_ad(nchannels)
Real(Kind=jprb) :: rad_layer_ad(profiles(1) % nlevels,nchannels)
Real(Kind=jprb) :: rad_surfair_ad(nchannels)
Real(Kind=jprb) :: rad_skin_ad(nchannels)
Real(Kind=jprb) :: rad_down_ad(profiles(1) % nlevels, nchannels)
Real(Kind=jprb) :: rad_down_cloud_ad(profiles(1) % nlevels, nchannels)
Real(Kind=jprb) :: rad_tmp_ad(nchannels)
Real(Kind=jprb) :: meanrad_up_ad(nchannels)
! Real(Kind=jprb) :: rad_up_ad(profiles(1) % nlevels,0:nstreams)
! Real(Kind=jprb) :: rad_dwn_ad(profiles(1) % nlevels,0:nstreams)
Real(Kind=jprb) :: rad_up_ad_chan(nchannels,profiles(1) % nlevels,0:nstreams)
Real(Kind=jprb) :: rad_dwn_ad_chan(nchannels,profiles(1) % nlevels,0:nstreams)
Real(Kind=jprb) :: zup_ad(profiles(1) % nlevels,0:nstreams,nchannels)
Real(Kind=jprb) :: zdown_ad(profiles(1) % nlevels,0:nstreams,nchannels)
Real(Kind=jprb) :: meanrad_down_ad(nchannels)
Real(Kind=jprb) :: z4pi_r, pi_r
Real(Kind=jprb) :: tau_prod
Real(Kind=jprb) :: dtau_lay,daux_lay
Real(Kind=jprb) :: b1_1,b2_1,b3_1
Real(Kind=jprb) :: b1_2,b2_2,b3_2
Real(Kind=jprb) :: b1_3(0:nstreams,nchannels),b2_3(0:nstreams,nchannels),b3_3(0:nstreams,nchannels)
Real(Kind=jprb) :: b1_ad
Real(Kind=jprb) :: b2_ad
Real(Kind=jprb) :: b3_ad
Real(Kind=jprb) :: fac1_1_ad
Real(Kind=jprb) :: fac2_1_ad
Real(Kind=jprb) :: fac3_1_ad
Real(Kind=jprb) :: fac4_1_ad
Real(Kind=jprb) :: fac5_1_ad
Real(Kind=jprb) :: fac6_1_ad
Real(Kind=jprb) :: fac7_1_ad
Real(Kind=jprb) :: fac1_2_ad
Real(Kind=jprb) :: fac2_2_ad
Real(Kind=jprb) :: fac3_2_ad
Real(Kind=jprb) :: fac4_2_ad
Real(Kind=jprb) :: fac5_2_ad
Real(Kind=jprb) :: fac6_2_ad
Real(Kind=jprb) :: fac7_2_ad
Real(Kind=jprb) :: fac1_3_ad
Real(Kind=jprb) :: fac2_3_ad
Real(Kind=jprb) :: fac3_3_ad
Real(Kind=jprb) :: fac4_3_ad
Real(Kind=jprb) :: fac5_3_ad
Real(Kind=jprb) :: fac6_3_ad
Real(Kind=jprb) :: fac7_3_ad

Integer(Kind=jpim) :: i,j,lev,lev1,lev2,prof,chan,ist,kchannels
Integer(Kind=jpim) :: pol_id       ! polarisation indice
Integer(Kind=jpim) :: aux_levels(nchannels)
Integer(Kind=jpim) :: aux_nearestlev_surf(nchannels)
Real(Kind=jprb)    :: aux_pfraction(nchannels)
Real(Kind=jprb)    :: aj
Real(Kind=jprb)    :: od_singlelayer_r

! Type(profile_aux),   Pointer   :: aux
! Type(profile_aux),   Pointer   :: aux_ad
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------
!----------------------------------------------------------------------------
! initialise radiance structure cloud flag

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_AD',0_jpim,ZHOOK_HANDLE)
z4pi_r = 1.0_JPRB/(4._jprb*pi)
pi_r = 1.0_JPRB/pi

!----------------------------
!9. Convert radiances to BTs 
!----------------------------
! if input AD unit is temperature, convert it in radiance
if ( switchrad )  then
  Call rttov_calcbt_ad(  &
   & nchannels,      &! in
   & channels,       &! in
   & coef,           &! in
   & rad,            &! in
   & rad_ad     )     ! inout   output is only rad_ad%total 
endif

! initialisation of local variables
cfraction_ad(:)   = 0._JPRB
rad_layer_ad(:,:) = 0._JPRB
rad_surfair_ad(:) = 0._JPRB
rad_skin_ad(:)    = 0._JPRB
rad_down_ad(:,:)       = 0._JPRB
rad_down_cloud_ad(:,:) = 0._JPRB
b1_ad                  = 0._JPRB
b2_ad                  = 0._JPRB
b3_ad                  = 0._JPRB
rad_ad%upclear(:)      = 0._JPRB
rad_ad%reflclear(:)    = 0._JPRB
meanrad_up_ad(:)       = 0._JPRB
meanrad_down_ad(:)     = 0._JPRB
zdown_ad(:,:,:)        = 0._jprb
zup_ad(:,:,:)          = 0._jprb

Do i = 1, nchannels
  cfraction(i) = aux_prof( lprofiles(i) )%cfraction
End Do
!---------------------------
!8. calculate total radiance
!---------------------------

If(addaerosl.OR.addclouds)then
  rad_ad%cloudy(:)=rad_ad % total(:)
Else
  rad_ad%clear(:)  = rad_ad%clear(:) + (1 - cfraction(:)) * rad_ad%total(:)
  rad_ad%cloudy(:) = cfraction(:) * rad_ad%total(:)
  cfraction_ad(:)  = ( rad%cloudy(:) - rad%clear(:) ) * rad_ad%total(:)
Endif

Do i = 1, nchannels
  aux_prof_ad( lprofiles(i) )%cfraction =&
   & aux_prof_ad( lprofiles(i) )%cfraction + cfraction_ad(i) 
End Do

!----------------------------------------
!7. calculate complex cloudy radiances
!----------------------------------------
If(addaerosl.or.addclouds)then
  Do i = 1, nchannels
    prof=lprofiles(i)
    rad_ad % clear(i)     = rad_ad % clear(i)+rad_ad % cloudy(i)*ircld%XSTRCLR(prof)
    ircld_ad%XSTRCLR(prof)= ircld_ad%XSTRCLR(prof)+rad_ad % cloudy(i)*rad % clear(i)

    do ist=ircld%nstream(prof),1,-1
      if(ist==1)then
        auxrad_stream_ad % cloudy(ist,i)=auxrad_stream_ad % cloudy(ist,i)  + &
         & rad_ad % cloudy(i)*(ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof)) 

        ircld_ad%xstr(ist+1,prof)=ircld_ad%xstr(ist+1,prof)+rad_ad % cloudy(i)       * &
         & auxrad_stream % cloudy(ist,i) 

        ircld_ad%xstr(ist,prof)=ircld_ad%xstr(ist,prof)-rad_ad % cloudy(i)           * &
         & auxrad_stream % cloudy(ist,i) 

      else
        auxrad_stream_ad % cloudy(ist,i)=auxrad_stream_ad % cloudy(ist,i)  + &
         & rad_ad % cloudy(i)*(ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof)) 

        ircld_ad%xstr(ist+1,prof)=ircld_ad%xstr(ist+1,prof)+rad_ad % cloudy(i)       * &
         & auxrad_stream % cloudy(ist,i) 

        ircld_ad%xstr(ist,prof)=ircld_ad%xstr(ist,prof)-rad_ad % cloudy(i)           * &
         & auxrad_stream % cloudy(ist,i) 

      endif
    Enddo
  End do
  !
Else  
  !-------------------------------------------------
  !6. calculate overcast and simple cloudy radiances
  !-------------------------------------------------
  Do i = 1, nchannels
    !    aux     => aux_prof(    lprofiles(i) )
    !    aux_ad  => aux_prof_ad( lprofiles(i) )

    !--------------------------------------------
    !6.2 Interpolate to given cloud-top pressures
    !--------------------------------------------
    lev = aux_prof(    lprofiles(i) ) % nearestlev_ctp
    rad_ad%overcast(lev,i)   = rad_ad%overcast(lev,i) +&
     & (1 - aux_prof(    lprofiles(i) ) % pfraction_ctp) * rad_ad%cloudy(i)

    rad_ad%overcast(lev-1,i) = rad_ad%overcast(lev-1,i) +&
     & aux_prof(    lprofiles(i) ) % pfraction_ctp * rad_ad%cloudy(i)

    aux_prof_ad( lprofiles(i) ) % pfraction_ctp = aux_prof_ad( lprofiles(i) ) % pfraction_ctp +&
     & (rad%overcast(lev-1,i)  - rad%overcast(lev,i)) * rad_ad%cloudy(i)
    lev = aux_prof(    lprofiles(i) ) % nearestlev_surf
    aux_nearestlev_surf(i) = lev
    aux_pfraction(i) = aux_prof(    lprofiles(i) ) % pfraction_surf
    lev2 = lev - 1
    If ( aux_pfraction(i) < 0.0_JPRB ) lev2 = lev2 + 1
    aux_levels(i) = lev2
  End Do

  !--------------------------------------------
  !6.1 Upwelling radiances
  !--------------------------------------------
  zup_ad(:,0,:)    = zup_ad(:,0,:)    + rad_ad % overcast(:,:)
  rad_layer_ad(:,:) = rad_layer_ad(:,:) + rad_ad % overcast(:,:) * transmission % tau_layer(:,0,:)
  transmission_ad % tau_layer(:,0,:) = transmission_ad % tau_layer(:,0,:) + rad_ad % overcast(:,:) *&
   & auxrad%layer(:,:)
  rad_ad % overcast(:,:) = 0._JPRB

Endif

rad_ad % cloudy=0._jprb

!--------------------------------
!5. cosmic temperature correction
!--------------------------------

!calculate planck function corresponding to tcosmic=2.7k
!deblonde tcosmic for microwave sensors only

If ( addcosmic ) Then
  Do i = 1, nchannels
    prof=lprofiles(i)
    do ist=ircld%nstream(prof),0,-1
      if(ist==0)then
        reflectivity_ad(i)=reflectivity_ad(i)+rad_ad % clear(i)*auxrad%cosmic(i)     * &
         & transmission % tau_surf(ist,i)*transmission % tau_surf(ist,i) 

        transmission_ad%tau_surf(ist,i)=transmission_ad%tau_surf(ist,i)  + &
         & rad_ad % clear(i)*2 * reflectivity(i)*auxrad%cosmic(i)                 * &
         & transmission % tau_surf(ist,i) 

      else
        reflectivity_ad(i)=reflectivity_ad(i)+auxrad_stream_ad%cloudy(ist,i)   * &
         & auxrad%cosmic(i) * transmission % tau_surf(ist,i)                *  &
         & transmission % tau_surf(ist,i) 

        transmission_ad%tau_surf(ist,i)=transmission_ad%tau_surf(ist,i)  + &
         & auxrad_stream_ad%cloudy(ist,i)*2*reflectivity(i)*auxrad%cosmic(i)* &
         & transmission % tau_surf(ist,i) 
      endif
    enddo
  enddo
Endif

!----------------------------------------------------------------------------------------
! 4. solar contribution
!----------------------------------------------------------------------------------------
if(coef%fmv_model_ver == 9)then
  Do i=1,nchannels
    prof=lprofiles(i)
    chan=channels(i)

    do ist=ircld%nstream(prof),1,-1
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          if(profiles(prof)%skin%surftype==surftype_sea)then
            if(sunglint(prof)%windsp==0)then
              sunglint_ad(prof)%glint=sunglint_ad(prof)%glint                    + &
               & auxrad_stream_ad%cloudy(ist,i)                        * &
               & coef % ss_solar_spectrum(chan)                              * &
               & transmission % tausun_surf(ist,i)                     * &
               & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
              transmission_ad % tausun_surf(ist,i)=                          &
               & transmission_ad % tausun_surf(ist,i)                  + &
               & auxrad_stream_ad%cloudy(ist,i)                        * &
               & coef % ss_solar_spectrum(chan)                              * &
               & sunglint(prof)%glint * fresnrefl(i)                      * &
               & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
              fresnrefl_ad(i)=fresnrefl_ad(i)                              + &
               & auxrad_stream_ad%cloudy(ist,i)                        * &
               & coef % ss_solar_spectrum(chan)                              * &
               & sunglint(prof)%glint*transmission % tausun_surf(ist,i)* &
               & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

            else
              sunglint_ad(prof)%glint=sunglint_ad(prof)%glint                    + &
               & auxrad_stream_ad%cloudy(ist,i)                        * &
               & coef % ss_solar_spectrum(chan)                              * &
               & transmission % tausun_surf(ist,i)*fresnrefl(i) 
              transmission_ad % tausun_surf(ist,i)=                          &
               & transmission_ad % tausun_surf(ist,i)                  + &
               & auxrad_stream_ad%cloudy(ist,i)                        * &
               & coef % ss_solar_spectrum(chan)                              * &
               & sunglint(prof)%glint*fresnrefl(i) 
              fresnrefl_ad(i)=fresnrefl_ad(i)                              + &
               & auxrad_stream_ad%cloudy(ist,i)                        * &
               & coef % ss_solar_spectrum(chan)                              * &
               & sunglint(prof)%glint*transmission % tausun_surf(ist,i) 

            endif
          else if (profiles(prof)%skin%surftype==surftype_land)then
            reflectivity_ad(i)=reflectivity_ad(i)                                + &
             & auxrad_stream_ad%cloudy(ist,i)                        * &
             & transmission % tausun_surf(ist,i)                     * &
             & coef % ss_solar_spectrum(chan)                              * &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
            transmission_ad % tausun_surf(ist,i)=                            &
             & transmission_ad % tausun_surf(ist,i)                  + &
             & auxrad_stream_ad%cloudy(ist,i)*reflectivity(i)        * &
             & coef % ss_solar_spectrum(chan)                              * &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
          endif
        endif
      endif
    enddo
  enddo
  ist=0
  Do i=1,nchannels
    prof=lprofiles(i)
    chan=channels(i)
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then
        if(profiles(prof)%skin%surftype==surftype_sea)then
          if(sunglint(prof)%windsp==0)then
            sunglint_ad(prof)%glint=sunglint_ad(prof)%glint                    + &
             & rad_ad % clear(i)*coef % ss_solar_spectrum(chan)            * &
             & transmission % tausun_surf(ist,i)                     * &
             & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
            transmission_ad % tausun_surf(ist,i)=                          &
             & transmission_ad % tausun_surf(ist,i)                  + &
             & rad_ad % clear(i)*coef % ss_solar_spectrum(chan)            * &
             & sunglint(prof)%glint * fresnrefl(i)                      * &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
            fresnrefl_ad(i)=fresnrefl_ad(i)                              + &
             & rad_ad % clear(i)*coef % ss_solar_spectrum(chan)            * &
             & sunglint(prof)%glint*transmission % tausun_surf(ist,i)* &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

          else
            sunglint_ad(prof)%glint=sunglint_ad(prof)%glint                    + &
             & rad_ad % clear(i)*coef % ss_solar_spectrum(chan)            * &
             & transmission % tausun_surf(ist,i)*fresnrefl(i) 
            transmission_ad % tausun_surf(ist,i)=                          &
             & transmission_ad % tausun_surf(ist,i)                  + &
             & rad_ad % clear(i)*coef % ss_solar_spectrum(chan)            * &
             & sunglint(prof)%glint*fresnrefl(i) 
            fresnrefl_ad(i)=fresnrefl_ad(i)                              + &
             & rad_ad % clear(i)*coef % ss_solar_spectrum(chan)            * &
             & sunglint(prof)%glint*transmission % tausun_surf(ist,i) 
          endif
        else if (profiles(prof)%skin%surftype==surftype_land)then
          reflectivity_ad(i)=reflectivity_ad(i)                                + &
           & rad_ad % clear(i)*transmission % tausun_surf(ist,i)   * &
           & coef % ss_solar_spectrum(chan)                              * &
           & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
          transmission_ad % tausun_surf(ist,i)=                            &
           & transmission_ad % tausun_surf(ist,i)                  + &
           & rad_ad % clear(i)*reflectivity(i)                           * &
           & coef % ss_solar_spectrum(chan)                              * &
           & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

        endif
      endif
    endif
  enddo
endif

! clear sky radiance without reflection term

kchannels=nchannels
Do i = 1, nchannels
  prof=lprofiles(i)
  emissivity_ad(i)  = emissivity_ad(i) + rad_ad % upclear(i)                         * &
   & auxrad%skin(i) * transmission % tau_surf(0,i) 
  transmission_ad % tau_surf(0,i)    = transmission_ad % tau_surf(0,i)   + &
   & rad_ad % upclear(i) *auxrad%skin(i) * emissivity(i) 
  rad_skin_ad(i)    = rad_skin_ad(i)   + rad_ad % upclear(i)                         * &
   & emissivity(i) * transmission % tau_surf(0,i) 
Enddo

!-----------------------
!3. surface contribution
!-----------------------
!rad_ad % clear(:) = rad_ad % clear(:)

Do i = 1, nchannels
  prof=lprofiles(i)
  do ist=ircld%nstream(prof),1,-1
    emissivity_ad(i)  = emissivity_ad(i) + auxrad_stream_ad%cloudy(ist,i)    * &
     & auxrad%skin(i) * transmission % tau_surf(ist,i)

    transmission_ad % tau_surf(ist,i) = transmission_ad%tau_surf(ist,i)+ &
     & auxrad_stream_ad%cloudy(ist,i) *auxrad%skin(i) * emissivity(i)

    rad_skin_ad(i)    = rad_skin_ad(i)   + auxrad_stream_ad%cloudy(ist,i)    * &
     & emissivity(i) * transmission % tau_surf(ist,i)

  enddo
Enddo
ist=0
Do i = 1, kchannels
  prof=lprofiles(i)
  emissivity_ad(i)  = emissivity_ad(i) + rad_ad % clear(i)                       * &
   & auxrad%skin(i) * transmission % tau_surf(ist,i) 

  transmission_ad % tau_surf(ist,i)=transmission_ad % tau_surf(ist,i)+ &
   & rad_ad % clear(i) *auxrad%skin(i) * emissivity(i) 

  rad_skin_ad(i)    = rad_skin_ad(i)   + rad_ad % clear(i) *emissivity(i)        * &
   & transmission % tau_surf(ist,i) 

Enddo


Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  !   aux   => aux_prof(    lprofiles(i) )
  rad_tmp_ad(i)        = 0._JPRB

  !-------------------------------------------------------------------------------------
  !2.3 near-surface layer
  !-------------------------------------------------------------------------------------
  ! add upward and downward parts
  !---Repeat direct calculations------------------------------------------------------------

  lev = aux_prof(    lprofiles(i) ) % nearestlev_surf - 1
  If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) lev = lev + 1     

  If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB )then
    lev1=lev
  else
    lev1=lev+1
  endif

  do ist=1,ircld%nstream(prof)

    If (.not. rt8_mode)then  !----------New Code---------------------------------------------



      if(transmission % tau_layer(lev,ist,i)>=0._JPRB.and.                       &
       & transmission % tau_surf(ist,i)<0._JPRB)then 

        auxrad_stream%meanrad_up(ist,i) = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) )   * &
         & ( transmission % tau_layer(lev,ist,i)                               - &
         & transmission % tau_surf(ist,i) ) 

        If ( transmission % tau_surf(ist,i) > min_tau ) Then
          auxrad_stream%rad_tmp(ist,i) = auxrad_stream%meanrad_up(ist,i)        / &
           & ( transmission % tau_layer(lev,ist,i)               * &
           & transmission % tau_surf(ist,i) ) 
        Else
          auxrad_stream%rad_tmp(ist,i)    = 0.0_JPRB
        End If

        auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)

      else if(transmission%od_sfrac(ist,i)<min_od.OR.                            &
       & ((transmission % tau_layer(lev,ist,i)                                 - &
       & transmission % tau_surf(ist,i))<min_od))THEN 
        auxrad_stream%meanrad_up(ist,i)=0._JPRB
        auxrad_stream%rad_tmp(ist,i) = 0._JPRB
        auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)
        auxrad_stream%meanrad_up(ist,i)   = auxrad_stream%up(ist,lev,i) + auxrad_stream%meanrad_up(ist,i)
      else
        B1_3(ist,i)=                       auxrad%layer(lev,i)               * &
         & (transmission % tau_layer(lev,ist,i)  - &
         & transmission % tau_surf(ist,i)) 

        B2_3(ist,i)=                             (auxrad%surfair(i)                - &
         & auxrad%layer(lev,i))                        * &
         & transmission % tau_surf(ist,i) 

        B3_3(ist,i)=                             (auxrad%surfair(i)                - &
         & auxrad%layer(lev,i))             * &
         & (transmission % tau_layer(lev,ist,i)                   - &
         & transmission % tau_surf(ist,i))                       / &
         & (transmission %od_sfrac (ist,i)) 


        auxrad_stream%meanrad_up(ist,i)=B1_3(ist,i)-B2_3(ist,i)+B3_3(ist,i)

        IF (transmission % tau_surf(ist,i) > min_tau) THEN
          auxrad_stream%rad_tmp(ist,i) = &
           & (B1_3(ist,i)-B3_3(ist,i))          / &
           & (transmission % tau_layer(lev,ist,i)                                 * &
           & transmission % tau_surf(ist,i))                                      + &
           & B2_3(ist,i)/(transmission % tau_surf(ist,i))**2 
        ELSE
          auxrad_stream%rad_tmp(ist,i) = 0._JPRB
        ENDIF

        auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)
        auxrad_stream%meanrad_up(ist,i)   = auxrad_stream%up(ist,lev,i) + auxrad_stream%meanrad_up(ist,i)
      endif
      !---Scattering of the solar beam----------------------------------------------------------

      if(addaerosl.or.addclouds)then
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then

            !--------------Upward single scattering of the solar beam---------------------------------

            auxrad_stream%fac1_3(ist,i)=                                        &
             & coef % ss_solar_spectrum(chan)                                       * &
             & transmission_scatt_ir_stream%azphacup(ist,i,lev)*z4pi_r 

            auxrad_stream%fac2_3(ist,i)=                                        &
             & transmission_scatt_ir_stream%ssa(ist,i,lev) 

            auxrad_stream%fac3_3(ist,i)=                                        &
             & raytracing%pathsat(lev,prof)                                        / &
             & (raytracing%pathsun(lev,prof)+raytracing%pathsat(lev,prof)) 

            auxrad_stream%fac4_3(ist,i)=                                        &
             & exp(-transmission % odsun_sfrac(ist,i)) 

            auxrad_stream%fac5_3(ist,i)=                                        &
             & exp(-transmission % od_sfrac(ist,i)) 

            auxrad_stream%fac6_3(ist,i)=                                        &
             & coef % ss_solar_spectrum(chan)                                      * &
             & transmission_scatt_ir_stream%azphacdo(ist,i,lev)*z4pi_r 

            auxrad_stream%meanrad_up(ist,i)=auxrad_stream%meanrad_up(ist,i)+ &
             & auxrad_stream%fac1_3(ist,i)* &
             & auxrad_stream%fac2_3(ist,i)                                   * &
             & auxrad_stream%fac3_3(ist,i)                                   * &
             & (transmission % tausun_layer(lev,ist,i)                       - &
             & transmission % tausun_surf(ist,i)) 

            !--------------Downward single scattering of the solar beam-------------------------------

            if(raytracing%pathsat(lev1,prof) /=                                     &
             & raytracing%pathsun(lev1,prof))then 

              auxrad_stream%fac7_3(ist,i)=                                      &
               & raytracing%pathsat(lev1,prof)                                / &
               & (raytracing%pathsun(lev1,prof)                               - &
               & raytracing%pathsat(lev1,prof)) 

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              auxrad_stream%meanrad_down(ist,i)=auxrad_stream%meanrad_down(ist,i)              + &
               & auxrad_stream%fac6_3(ist,i)                              * &
               & auxrad_stream%fac2_3(ist,i)                              * &
               & auxrad_stream%fac7_3(ist,i)                              * &
               & (auxrad_stream%fac5_3(ist,i)                             - &
               & auxrad_stream%fac4_3(ist,i))                             * &
               & transmission %tausun_layer(lev,ist,i)                    / &
               & (transmission %tau_layer(lev,ist,i)                      * &
               & transmission %tau_surf(ist,i)) 
              endif
              auxrad_stream%meanrad_down_ref(ist,i)=auxrad_stream%meanrad_down(ist,i)

              if(auxrad_stream%meanrad_down(ist,i)<0._jprb)then
                auxrad_stream%meanrad_down(ist,i)=0._jprb
              endif

            else
              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              auxrad_stream%meanrad_down(ist,i)=auxrad_stream%meanrad_down(ist,i)                               + &
               & auxrad_stream%fac6_3(ist,i)                              * &
               & auxrad_stream%fac2_3(ist,i)                              * &
               & auxrad_stream%fac4_3(ist,i)                              * &
               & transmission %tausun_layer(lev,ist,i)                    * &
               & transmission % odsun_sfrac(ist,i)                        / &
               & (transmission %tau_layer(lev,ist,i)                      * &
               & transmission %tau_surf(ist,i)) 
              endif
              auxrad_stream%meanrad_down_ref(ist,i)=auxrad_stream%meanrad_down(ist,i)

              if(auxrad_stream%meanrad_down(ist,i)<0._jprb)then
                auxrad_stream%meanrad_down(ist,i)=0._jprb
              endif

            endif
          endif
        endif
      endif

    Else  !---------------Old Code-------------------------------------------------------

      lev = aux_prof(    lprofiles(i) ) % nearestlev_surf - 1
      If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) lev = lev + 1

      auxrad_stream%meanrad_up(ist,i) = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) )    * &
       & ( transmission % tau_layer(lev,ist,i)                               - &
       & transmission % tau_surf(ist,i) ) 

      If ( transmission % tau_surf(ist,i) > min_tau ) Then
        auxrad_stream%rad_tmp(ist,i) = auxrad_stream%meanrad_up(ist,i)                       / &
         & ( transmission % tau_layer(lev,ist,i)                               * &
         & transmission % tau_surf(ist,i) ) 
      Else
        auxrad_stream%rad_tmp(ist,i)    = 0.0_JPRB
      End If

      auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)
      !RWS auxrad_stream%meanrad_up(ist,i) = auxrad_stream%up(ist,lev,i) + auxrad_stream%meanrad_up(ist,i)
    Endif
  enddo
end do
ist=0
!cdir nodep
Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
  !   aux   => aux_prof(    lprofiles(i) )
  rad_tmp_ad(i)        = 0._JPRB

  !-------------------------------------------------------------------------------------
  !2.3 near-surface layer
  !-------------------------------------------------------------------------------------
  ! add upward and downward parts
  !---Repeat direct calculations------------------------------------------------------------

  If (.not. rt8_mode)then  !----------New Code---------------------------------------------

    lev = aux_prof(    lprofiles(i) ) % nearestlev_surf - 1
    If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) lev = lev + 1     
    If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) then
      lev1=lev
    else
      lev1=lev+1
    endif

    if(transmission % tau_layer(lev,ist,i)>=0._JPRB.and.                       &
     & transmission % tau_surf(ist,i)<0._JPRB)then 

      auxrad_stream%meanrad_up(ist,i) = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) )   * &
       & ( transmission % tau_layer(lev,ist,i)                               - &
       & transmission % tau_surf(ist,i) ) 

      If ( transmission % tau_surf(ist,i) > min_tau ) Then
        auxrad_stream%rad_tmp(ist,i) = auxrad_stream%meanrad_up(ist,i)        / &
         & ( transmission % tau_layer(lev,ist,i)               * &
         & transmission % tau_surf(ist,i) ) 
      Else
        auxrad_stream%rad_tmp(ist,i)    = 0.0_JPRB
      End If

      auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)

! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) auxrad_stream%meanrad_up(ist,i) = 0.0_jprb

    else if(transmission%od_sfrac(ist,i)<min_od.OR.                            &
     & ((transmission % tau_layer(lev,ist,i)                                 - &
     & transmission % tau_surf(ist,i))<min_od))THEN 
      auxrad_stream%meanrad_up(ist,i)=0._JPRB
      auxrad_stream%rad_tmp(ist,i) = 0._JPRB
      auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)
      auxrad_stream%meanrad_up(ist,i)   = auxrad_stream%up(ist,lev,i) + auxrad_stream%meanrad_up(ist,i)
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) auxrad_stream%meanrad_up(ist,i) = 0.0_jprb
    else
      B1_3(ist,i)=                       auxrad%layer(lev,i)               * &
       & (transmission % tau_layer(lev,ist,i)  - &
       & transmission % tau_surf(ist,i)) 

      B2_3(ist,i)=                             (auxrad%surfair(i)                - &
       & auxrad%layer(lev,i))                        * &
       & transmission % tau_surf(ist,i) 

      B3_3(ist,i)=                             (auxrad%surfair(i)                - &
       & auxrad%layer(lev,i))             * &
       & (transmission % tau_layer(lev,ist,i)                   - &
       & transmission % tau_surf(ist,i))                       / &
       & (transmission %od_sfrac (ist,i)) 


      auxrad_stream%meanrad_up(ist,i)=B1_3(ist,i)-B2_3(ist,i)+B3_3(ist,i)

      IF (transmission % tau_surf(ist,i) > min_tau) THEN
        auxrad_stream%rad_tmp(ist,i) = &
         & (B1_3(ist,i)-B3_3(ist,i))          / &
         & (transmission % tau_layer(lev,ist,i)                                 * &
         & transmission % tau_surf(ist,i))                                      + &
         & B2_3(ist,i)/(transmission % tau_surf(ist,i))**2 
      ELSE
        auxrad_stream%rad_tmp(ist,i) = 0._JPRB
      ENDIF
      auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)
      auxrad_stream%meanrad_up(ist,i)   = auxrad_stream%up(ist,lev,i) + auxrad_stream%meanrad_up(ist,i)
    endif
    !---Scattering of the solar beam----------------------------------------------------------

    if(addaerosl.or.addclouds)then
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then

          !--------------Upward single scattering of the solar beam---------------------------------

          auxrad_stream%fac1_3(ist,i)=                                        &
           & coef % ss_solar_spectrum(chan)                                       * &
           & transmission_scatt_ir_stream%azphacup(ist,i,lev)*z4pi_r 

          auxrad_stream%fac2_3(ist,i)=                                        &
           & transmission_scatt_ir_stream%ssa(ist,i,lev) 

          auxrad_stream%fac3_3(ist,i)=                                        &
           & raytracing%pathsat(lev,prof)                                        / &
           & (raytracing%pathsun(lev,prof)+raytracing%pathsat(lev,prof)) 

          auxrad_stream%fac4_3(ist,i)=                                        &
           & exp(-transmission % odsun_sfrac(ist,i)) 

          auxrad_stream%fac5_3(ist,i)=                                        &
           & exp(-transmission % od_sfrac(ist,i)) 

          auxrad_stream%fac6_3(ist,i)=                                        &
           & coef % ss_solar_spectrum(chan)                                      * &
           & transmission_scatt_ir_stream%azphacdo(ist,i,lev)*z4pi_r 

          auxrad_stream%meanrad_up(ist,i)=auxrad_stream%meanrad_up(ist,i)+ &
           & auxrad_stream%fac1_3(ist,i)* &
           & auxrad_stream%fac2_3(ist,i)                                   * &
           & auxrad_stream%fac3_3(ist,i)                                   * &
           & (transmission % tausun_layer(lev,ist,i)                       - &
           & transmission % tausun_surf(ist,i)) 

          !--------------Downward single scattering of the solar beam-------------------------------

          if(raytracing%pathsat(lev1,prof) /=                                     &
           & raytracing%pathsun(lev1,prof))then 

            auxrad_stream%fac7_3(ist,i)=                                      &
             & raytracing%pathsat(lev1,prof)                                / &
             & (raytracing%pathsun(lev1,prof)                               - &
             & raytracing%pathsat(lev1,prof)) 

            if(transmission %tau_layer(lev,ist,i)>min_tau)then
            auxrad_stream%meanrad_down(ist,i)=auxrad_stream%meanrad_down(ist,i)              + &
             & auxrad_stream%fac6_3(ist,i)                              * &
             & auxrad_stream%fac2_3(ist,i)                              * &
             & auxrad_stream%fac7_3(ist,i)                              * &
             & (auxrad_stream%fac5_3(ist,i)                             - &
             & auxrad_stream%fac4_3(ist,i))                             * &
             & transmission %tausun_layer(lev,ist,i)                    / &
             & (transmission %tau_layer(lev,ist,i)                      * &
             & transmission %tau_surf(ist,i)) 
             endif
            auxrad_stream%meanrad_down_ref(ist,i)=auxrad_stream%meanrad_down(ist,i)

            if(auxrad_stream%meanrad_down(ist,i)<0._jprb)then
              auxrad_stream%meanrad_down(ist,i)=0._jprb
            endif

          else
            if(transmission %tau_layer(lev,ist,i)>min_tau)then
            auxrad_stream%meanrad_down(ist,i)=auxrad_stream%meanrad_down(ist,i)                               + &
             & auxrad_stream%fac6_3(ist,i)                              * &
             & auxrad_stream%fac2_3(ist,i)                              * &
             & auxrad_stream%fac4_3(ist,i)                              * &
             & transmission %tausun_layer(lev,ist,i)                    * &
             & transmission % odsun_sfrac(ist,i)                        / &
             & (transmission %tau_layer(lev,ist,i)                      * &
             & transmission %tau_surf(ist,i)) 
            endif
            auxrad_stream%meanrad_down_ref(ist,i)=auxrad_stream%meanrad_down(ist,i)

            if(auxrad_stream%meanrad_down(ist,i)<0._jprb)then
              auxrad_stream%meanrad_down(ist,i)=0._jprb
            endif

          endif
        endif
      endif
    endif

  Else  !---------------Old Code-------------------------------------------------------

    lev = aux_prof(    lprofiles(i) ) % nearestlev_surf - 1
    If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) lev = lev + 1

    auxrad_stream%meanrad_up(ist,i) = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) )    * &
     & ( transmission % tau_layer(lev,ist,i)                               - &
     & transmission % tau_surf(ist,i) ) 

    If ( transmission % tau_surf(ist,i) > min_tau ) Then
      auxrad_stream%rad_tmp(ist,i) = auxrad_stream%meanrad_up(ist,i)                       / &
       & ( transmission % tau_layer(lev,ist,i)                               * &
       & transmission % tau_surf(ist,i) ) 
    Else
      auxrad_stream%rad_tmp(ist,i)    = 0.0_JPRB
    End If

    auxrad_stream%meanrad_down(ist,i) = auxrad_stream%down(ist,lev,i) + auxrad_stream%rad_tmp(ist,i)
  Endif
end do

!-End of direct calculations--------------------------------------------------------------

Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)  
  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif

  !   aux     => aux_prof(    lprofiles(i) )
  !   aux_ad  => aux_prof_ad( lprofiles(i) )

  do ist=ircld%nstream(prof),1,-1
    ! add upward and downward parts
    lev = aux_prof(    lprofiles(i) ) % nearestlev_surf - 1
    If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) lev = lev + 1
    If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) then
      lev1=lev
    else
      lev1=lev+1
    endif
    meanrad_up_ad(i) =meanrad_up_ad(i)                                               + &
     & zup_ad(aux_prof(    lprofiles(i) ) % nearestlev_surf,ist,i) 
      meanrad_up_ad(i)=meanrad_up_ad(i)+auxrad_stream_ad%cloudy(ist,i)

      meanrad_down_ad(i)    =meanrad_down_ad(i)+ auxrad_stream_ad%cloudy(ist,i)* &
       & transmission % tau_surf(ist,i)*transmission % tau_surf(ist,i) * &
       & reflectivity(i) 

      transmission_ad % tau_surf(ist,i)  =                                       &
       & transmission_ad % tau_surf(ist,i)                                   + &
       & auxrad_stream_ad%cloudy(ist,i)                                      * &
       & 2._JPRB*transmission % tau_surf(ist,i)*reflectivity(i)              * &
       & auxrad_stream%meanrad_down(ist,i) 

      reflectivity_ad(i) = reflectivity_ad(i) + auxrad_stream_ad%cloudy(ist,i) * &
       & transmission % tau_surf(ist,i)*transmission % tau_surf(ist,i) * &
       & auxrad_stream%meanrad_down(ist,i) 

    If (.not. rt8_mode) Then !------------new code--------------------------------------------    
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim )meanrad_up_ad(i) = 0.0_jprb

      !-----Scattering of the solar beam----------------------------------------------------------

      if(addaerosl.or.addclouds)then
        if(profiles(prof)%addsolar)then
          fac1_3_ad = 0.0_jprb
          fac2_3_ad = 0.0_jprb
          fac3_3_ad = 0.0_jprb
          fac4_3_ad = 0.0_jprb
          fac5_3_ad = 0.0_jprb
          fac6_3_ad = 0.0_jprb
          fac7_3_ad = 0.0_jprb
          if(coef%ss_val_chn(chan)==1)then

            !--------------Downward single scattering of the solar beam-------------------------------

            if(raytracing%pathsat(lev1,prof) /=                                      &
             & raytracing%pathsun(lev1,prof))then 

              if(auxrad_stream%meanrad_down_ref(ist,i)<0._jprb)then
                meanrad_down_ad(i)=0._jprb
              endif

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              transmission_ad %tau_surf(ist,i)=                                  &
               & transmission_ad %tau_surf(ist,i)                               - &
               & meanrad_down_ad(i)                                             * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac7_3(ist,i)                                    * &
               & (auxrad_stream%fac5_3(ist,i)                                   - &
               & auxrad_stream%fac4_3(ist,i))                                   * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)**2) 

              transmission_ad %tau_layer(lev,ist,i)=                             &
               & transmission_ad %tau_layer(lev,ist,i)                          - &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac7_3(ist,i)                                    * &
               & (auxrad_stream%fac5_3(ist,i)                                   - &
               & auxrad_stream%fac4_3(ist,i))                                   * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)**2                         * &
               & transmission %tau_surf(ist,i))  

              transmission_ad %tausun_layer(lev,ist,i)=                          &
               & transmission_ad %tausun_layer(lev,ist,i)                       + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac7_3(ist,i)                                    * &
               & (auxrad_stream%fac5_3(ist,i)                                   - &
               & auxrad_stream%fac4_3(ist,i))                                   / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              fac4_3_ad                                   = &
               & fac4_3_ad                                 - &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac7_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              fac5_3_ad =                                   &
               & fac5_3_ad                                 + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac7_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i))  

              fac7_3_ad=                                    &
               & fac7_3_ad                                 + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & (auxrad_stream%fac5_3(ist,i)                                   - &
               & auxrad_stream%fac4_3(ist,i))                                   * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              fac2_3_ad=                                    &
               & fac2_3_ad                                 + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac7_3(ist,i)                                    * &
               & (auxrad_stream%fac5_3(ist,i)                                   - &
               & auxrad_stream%fac4_3(ist,i))                                   * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              fac6_3_ad=                                    &
               & fac6_3_ad                                 + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac7_3(ist,i)                                    * &
               & (auxrad_stream%fac5_3(ist,i)                                   - &
               & auxrad_stream%fac4_3(ist,i))                                   * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              raytracing_ad%pathsat(lev1,prof)= raytracing_ad%pathsat(lev1,prof) + &
               & fac7_3_ad                                 * &
               & raytracing%pathsun(lev1,prof)/ &
               & (raytracing%pathsun(lev1,prof)-raytracing%pathsat(lev1,prof))**2 

              raytracing_ad%pathsun(lev1,prof)=raytracing_ad%pathsun(lev1,prof)  - &
               & fac7_3_ad                                 * &
               & raytracing%pathsat(lev1,prof)/ &
               & (raytracing%pathsun(lev1,prof)-raytracing%pathsat(lev1,prof))**2 
             endif
            else

              if(auxrad_stream%meanrad_down_ref(ist,i)<0._jprb)then
                meanrad_down_ad(i)=0._jprb
              endif

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
               transmission_ad %tau_surf(ist,i)=                                  &
               & transmission_ad %tau_surf(ist,i)                               - &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac4_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          * &
               & transmission % odsun_sfrac(ist,i)                              / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)**2) 

              transmission_ad %tau_layer(lev,ist,i)=                             &
               & transmission_ad %tau_layer(lev,ist,i)                          - &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac4_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          * &
               & transmission % odsun_sfrac(ist,i)                              / &
               & (transmission %tau_layer(lev,ist,i)**2                         * &
               & transmission %tau_surf(ist,i)) 

              transmission_ad % odsun_sfrac(ist,i)=                              &
               & transmission_ad % odsun_sfrac(ist,i)                           + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac4_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              transmission_ad %tausun_layer(lev,ist,i)=                          &
               & transmission_ad %tausun_layer(lev,ist,i)                       + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac4_3(ist,i)                                    * &
               & transmission % odsun_sfrac(ist,i)                              / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i))  

              fac4_3_ad=                                    &
               & fac4_3_ad                                 + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          * &
               & transmission % odsun_sfrac(ist,i)                              / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              fac2_3_ad=                                    &
               & fac2_3_ad                                 + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac6_3(ist,i)                                    * &
               & auxrad_stream%fac4_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          * &
               & transmission % odsun_sfrac(ist,i)                              / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 

              fac6_3_ad                                   = &
               & fac6_3_ad                                 + &
               & meanrad_down_ad(i)                                                   * &
               & auxrad_stream%fac2_3(ist,i)                                    * &
               & auxrad_stream%fac4_3(ist,i)                                    * &
               & transmission %tausun_layer(lev,ist,i)                          * &
               & transmission % odsun_sfrac(ist,i)                              / &
               & (transmission %tau_layer(lev,ist,i)                            * &
               & transmission %tau_surf(ist,i)) 
             endif
            endif

            !--------------Upward single scattering of the solar beam---------------------------------

            transmission_ad % tausun_layer(lev,ist,i)=                          &
             & transmission_ad % tausun_layer(lev,ist,i)+meanrad_up_ad(i)     * &
             & auxrad_stream%fac1_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac3_3(ist,i) 

            transmission_ad % tausun_surf(ist,i)=                               &
             & transmission_ad % tausun_surf(ist,i)     -meanrad_up_ad(i)     * &
             & auxrad_stream%fac1_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac3_3(ist,i) 

            fac3_3_ad=                                     &
             & fac3_3_ad                                 + &
             & meanrad_up_ad(i)                                                     * &
             & auxrad_stream%fac1_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & (transmission % tausun_layer(lev,ist,i)                        - &
             & transmission % tausun_surf(ist,i)) 

            fac2_3_ad=                                     &
             & fac2_3_ad                                 + &
             & meanrad_up_ad(i)                                                     * &
             & auxrad_stream%fac1_3(ist,i)                                    * &
             & auxrad_stream%fac3_3(ist,i)                                    * &
             & (transmission % tausun_layer(lev,ist,i)                        - &
             & transmission % tausun_surf(ist,i)) 

            fac1_3_ad=                                     &
             & fac1_3_ad                                 + &
             & meanrad_up_ad(i)                                                     * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac3_3(ist,i)                                    * &
             & (transmission % tausun_layer(lev,ist,i)                        - &
             & transmission % tausun_surf(ist,i)) 

            transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)               = &
             & transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)            + &
             & fac6_3_ad*coef % ss_solar_spectrum(chan)*z4pi_r

            transmission_ad % od_sfrac(ist,i)                                 = &
             & transmission_ad % od_sfrac(ist,i)                              - &
             & fac5_3_ad                                 * &
             & exp(-transmission % od_sfrac(ist,i)) 

            transmission_ad % odsun_sfrac(ist,i)=                               &
             & transmission_ad % odsun_sfrac(ist,i)                           - &
             & fac4_3_ad                                 * &
             & exp(-transmission % odsun_sfrac(ist,i)) 

            raytracing_ad%pathsat(lev,prof)                                        = &
             & raytracing_ad%pathsat(lev,prof)+fac3_3_ad* &
             & raytracing%pathsun(lev,prof)                                        / &
             & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

            raytracing_ad%pathsun(lev,prof)                                        = &
             & raytracing_ad%pathsun(lev,prof)-fac3_3_ad* &
             & raytracing%pathsat(lev,prof)                                        / &
             & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

            transmission_scatt_ir_stream_ad%ssa(ist,i,lev)                    = &
             & transmission_scatt_ir_stream_ad%ssa(ist,i,lev)                 + &
             & fac2_3_ad 

            transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)               = &
             & transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)            + &
             & fac1_3_ad*coef % ss_solar_spectrum(chan)*z4pi_r

          endif
        endif
      endif


      if(transmission % tau_layer(lev,ist,i)>=0._JPRB.and.                       &
       & transmission % tau_surf(ist,i)<0._JPRB)then 

        !        lev = aux_levels(i)
        !meanrad_up_ad     = meanrad_up_ad

        zup_ad(lev,ist,i)  =zup_ad(lev,ist,i)  + &
         & meanrad_up_ad(i) 
        zdown_ad(lev,ist,i)=zdown_ad(lev,ist,i)+ &
         & meanrad_down_ad(i) 
        rad_tmp_ad(i)      = rad_tmp_ad(i) + meanrad_down_ad(i)                  ! cor 28/11

        meanrad_down_ad(i) = 0._JPRB

        ! on peut creer une variable intermediaire pour gagner
        ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)

        If ( transmission % tau_surf(ist,i) > min_tau ) Then
          tau_prod = transmission % tau_layer(lev,ist,i)                       * &
           & transmission % tau_surf(ist,i) 
          meanrad_up_ad(i) = meanrad_up_ad(i) + rad_tmp_ad(i)                        / &
           & tau_prod 
          transmission_ad % tau_layer(lev,ist,i) =                               &
           & transmission_ad % tau_layer(lev,ist,i) - rad_tmp_ad(i)             * &
           & auxrad_stream%meanrad_up(ist,i) *  transmission % tau_surf(ist,i)                / &
           & (tau_prod*tau_prod) 
          transmission_ad % tau_surf(ist,i)      =                               &
           & transmission_ad % tau_surf(ist,i)      - rad_tmp_ad(i)             * &
           & auxrad_stream%meanrad_up(ist,i)*transmission%tau_layer(lev,ist,i)                / &
           & (tau_prod*tau_prod) 
          rad_tmp_ad(i) = 0.0_JPRB
        Else
          rad_tmp_ad(i) = 0.0_JPRB
        End If

        ! on peut creer une variable intermediaire pour gagner
        ! du temps 0.5 * meanrad_up_ad * ( auxrad%surfair(i) + auxrad%layer(lev,i)
        ! rad_surfair_ad(i) est certainement inutile car plus utilise
        rad_surfair_ad(i)   = rad_surfair_ad(i)   + 0.5_JPRB * meanrad_up_ad(i)      * &
         & ( transmission % tau_layer(lev,ist,i)                                - &
         & transmission % tau_surf(ist,i) ) 

        rad_layer_ad(lev,i) = rad_layer_ad(lev,i) + 0.5_JPRB * meanrad_up_ad(i)      * &
         & ( transmission % tau_layer(lev,ist,i)                                - &
         & transmission % tau_surf(ist,i) ) 

        transmission_ad % tau_layer(lev,ist,i) =                                 &
         & transmission_ad % tau_layer(lev,ist,i) + 0.5_JPRB * meanrad_up_ad(i) * &
         & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

        transmission_ad % tau_surf(ist,i)      =                                 &
         & transmission_ad % tau_surf(ist,i)     - 0.5_JPRB * meanrad_up_ad(i)  * &
         & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

        meanrad_up_ad(i) = 0._JPRB

      else

        if(transmission%od_sfrac(ist,i)<min_od.OR.                               &
         & ((transmission % tau_layer(lev,ist,i)                                 - &
         & transmission % tau_surf(ist,i))<min_od))THEN 
          zup_ad(lev,ist,i)=zup_ad(lev,ist,i)  + &
           & meanrad_up_ad(i) 
          zdown_ad(lev,ist,i)=                                      &
           & zdown_ad(lev,ist,i)      + &
           & meanrad_down_ad(i) 
          rad_tmp_ad(i)=rad_tmp_ad(i)+meanrad_down_ad(i)

          rad_tmp_ad(i)     = 0.0_JPRB
          meanrad_up_ad(i)  = 0.0_JPRB
          meanrad_down_ad(i)= 0.0_JPRB

        else

          zup_ad(lev,ist,i)=zup_ad(lev,ist,i)  + &
           & meanrad_up_ad(i) 
          zdown_ad(lev,ist,i)=                                      &
           & zdown_ad(lev,ist,i)      + &
           & meanrad_down_ad(i) 
          rad_tmp_ad(i)=rad_tmp_ad(i)+meanrad_down_ad(i)

          meanrad_down_ad(i)=0._jprb
          IF (transmission % tau_surf(ist,i) > min_tau) THEN
            B1_AD=rad_tmp_ad(i)/(transmission % tau_layer(lev,ist,i)     * &
             & transmission % tau_surf(ist,i)) 
            B3_AD=-rad_tmp_ad(i)/(transmission % tau_layer(lev,ist,i)     * &
             & transmission % tau_surf(ist,i)) 
            B2_AD=rad_tmp_ad(i)/(transmission % tau_surf(ist,i))**2

            transmission_ad % tau_surf(ist,i)=                                   &
             & transmission_ad % tau_surf(ist,i)                                 - &
             & rad_tmp_ad(i)*2*B2_3(ist,i)                         / &
             & (transmission % tau_surf(ist,i))**3 
            transmission_ad % tau_layer(lev,ist,i)=                              &
             & transmission_ad % tau_layer(lev,ist,i)                            - &
             & rad_tmp_ad(i)                                                           * &
             & (B1_3(ist,i)-B3_3(ist,i))       /                                     &
             & (transmission % tau_layer(lev,ist,i)**2                           * &
             & transmission % tau_surf(ist,i)) 

            transmission_ad % tau_surf(ist,i)=                                    &
             & transmission_ad % tau_surf(ist,i)                                 - &
             & rad_tmp_ad(i)                                                           * &
             & (B1_3(ist,i)-B3_3(ist,i))       / &
             & (transmission % tau_layer(lev,ist,i)                              * &
             & transmission % tau_surf(ist,i)**2) 
            rad_tmp_ad(i)=0._JPRB
          ELSE
            B1_AD=0.0_JPRB
            B2_AD=0.0_JPRB
            B3_AD=0.0_JPRB
            rad_tmp_ad(i)=0._JPRB
          ENDIF

          B1_AD=B1_AD+meanrad_up_ad(i)
          B2_AD=B2_AD-meanrad_up_ad(i)
          B3_AD=B3_AD+meanrad_up_ad(i)

          meanrad_up_ad(i)=0._JPRB

          transmission_ad %od_sfrac (ist,i)=                                     &
           & transmission_ad %od_sfrac (ist,i)                                 - &
           & B3_AD*(auxrad%surfair(i)-auxrad%layer(lev,i))                           * &
           & (transmission % tau_layer(lev,ist,i)                              - &
           & transmission % tau_surf(ist,i))                                   / &
           & (transmission %od_sfrac (ist,i)**2) 

          transmission_ad % tau_surf(ist,i)=                                     &
           & transmission_ad % tau_surf(ist,i)-B3_AD                           * &
           & (auxrad%surfair(i)-auxrad%layer(lev,i))                                 / &
           & (transmission %od_sfrac (ist,i)) 

          transmission_ad % tau_layer(lev,ist,i)=                                &
           & transmission_ad % tau_layer(lev,ist,i)                            + &
           & B3_AD*(auxrad%surfair(i)-auxrad%layer(lev,i))                           / &
           & (transmission %od_sfrac (ist,i)) 

          rad_layer_ad(lev,i)=rad_layer_ad(lev,i)-B3_AD                              * &
           & (transmission % tau_layer(lev,ist,i)                              - &
           & transmission % tau_surf(ist,i))                                   / &
           & (transmission %od_sfrac (ist,i)) 

          rad_surfair_ad(i) =rad_surfair_ad(i) +B3_AD                                * &
           & (transmission % tau_layer(lev,ist,i)                              - &
           & transmission % tau_surf(ist,i))                                   / &
           & (transmission %od_sfrac (ist,i)) 

          !           B3_AD=0._JPRB

          transmission_ad % tau_surf(ist,i)=                                     &
           & transmission_ad % tau_surf(ist,i)                                 + &
           & B2_AD*(auxrad%surfair(i)-auxrad%layer(lev,i)) 

          rad_layer_ad(lev,i)=rad_layer_ad(lev,i)-B2_AD                              * &
           & transmission % tau_surf(ist,i) 

          rad_surfair_ad(i)=rad_surfair_ad(i)+B2_AD*transmission % tau_surf(ist,i)

          !           B2_AD=0._JPRB

          transmission_ad % tau_surf(ist,i)=                                     &
           & transmission_ad % tau_surf(ist,i)                                 - &
           & B1_AD*auxrad%layer(lev,i) 

          transmission_ad % tau_layer(lev,ist,i)=                                &
           & transmission_ad % tau_layer(lev,ist,i)                            + &
           & B1_AD*auxrad%layer(lev,i) 

          rad_layer_ad(lev,i)=rad_layer_ad(lev,i)+B1_AD                              * &
           & (transmission % tau_layer(lev,ist,i)                              - &
           & transmission % tau_surf(ist,i)) 

          !           B1_AD=0._JPRB

        endif
      endif
    Else   ! -------------------Old code------------------------------------------------

      !meanrad_up_ad     = meanrad_up_ad
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim )meanrad_up_ad(i) = 0.0_jprb

      zup_ad(lev,ist,i)   = zup_ad(lev,ist,i)  + &
       & meanrad_up_ad(i) 
      zdown_ad(lev,ist,i) = meanrad_down_ad(i)                                ! RWS
      rad_tmp_ad(i)      = rad_tmp_ad(i) + meanrad_down_ad(i)                 ! cor 28/11

      !RWS meanrad_up_ad(i)   = 0._JPRB
      meanrad_down_ad(i) = 0._JPRB

      ! on peut creer une variable intermediaire pour gagner
      ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)

      If ( transmission % tau_surf(ist,i) > min_tau ) Then
        tau_prod = transmission % tau_layer(lev,ist,i)                         * &
         & transmission % tau_surf(ist,i) 
        meanrad_up_ad(i) = meanrad_up_ad(i) + rad_tmp_ad(i)                          / &
         & tau_prod 
        transmission_ad % tau_layer(lev,ist,i) =                                 &
         & transmission_ad % tau_layer(lev,ist,i) - rad_tmp_ad(i)             * &
         & auxrad_stream%meanrad_up(ist,i)* transmission % tau_surf(ist,i)/(tau_prod*tau_prod) 
        transmission_ad % tau_surf(ist,i)      =                                 &
         & transmission_ad % tau_surf(ist,i)      - rad_tmp_ad(i)             * &
         & auxrad_stream%meanrad_up(ist,i)*transmission%tau_layer(lev,ist,i)/(tau_prod*tau_prod) 
        rad_tmp_ad(i) = 0.0_JPRB
      Else
        rad_tmp_ad(i) = 0.0_JPRB
      End If

      ! on peut creer une variable intermediaire pour gagner
      ! du temps 0.5 * meanrad_up_ad * ( auxrad%surfair(i) + auxrad%layer(lev,i)
      ! rad_surfair_ad(i) est certainement inutile car plus utilise
      rad_surfair_ad(i)   = rad_surfair_ad(i)   + 0.5_JPRB * meanrad_up_ad(i)        * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i) ) 

      rad_layer_ad(lev,i) = rad_layer_ad(lev,i) + 0.5_JPRB * meanrad_up_ad(i)        * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i) ) 

      transmission_ad % tau_layer(lev,ist,i) =                                   &
       & transmission_ad % tau_layer(lev,ist,i) + 0.5_JPRB * meanrad_up_ad(i) * &
       & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

      transmission_ad % tau_surf(ist,i)      =                                   &
       & transmission_ad % tau_surf(ist,i)     - 0.5_JPRB * meanrad_up_ad(i)  * &
       & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

      meanrad_up_ad(i) = 0._JPRB

    Endif  ! ---------------------------------------------------------------------------
  Enddo
End do
ist=0

!-2.3--- Near surface layer-------------------------------------------------------------
!     # nodep

Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif

  !   aux     => aux_prof(    lprofiles(i) )
  !   aux_ad  => aux_prof_ad( lprofiles(i) )

  ! add upward and downward parts
  lev = aux_prof(    lprofiles(i) ) % nearestlev_surf - 1
  If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) lev = lev + 1
  If ( aux_prof(    lprofiles(i) ) % pfraction_surf < 0.0_JPRB ) then
    lev1=lev
  else
    lev1=lev+1
  endif
  meanrad_up_ad(i) =meanrad_up_ad(i)                                    + &
   & zup_ad(aux_prof(lprofiles(i) ) % nearestlev_surf,ist,i) 
    meanrad_down_ad(i) = meanrad_down_ad(i)+  rad_ad % reflclear(i)     * &
     & transmission % tau_surf(ist,i)*transmission % tau_surf(ist,i) * &
     & reflectivity(i) 

    transmission_ad % tau_surf(ist,i)  =                                       &
     & transmission_ad % tau_surf(ist,i)                                   + &
     & rad_ad % reflclear(i)                                                     * &
     & 2._JPRB*transmission % tau_surf(ist,i)*reflectivity(i)              * &
     & auxrad_stream%meanrad_down(ist,i) 

    reflectivity_ad(i) = reflectivity_ad(i) + rad_ad % reflclear(i)                * &
     & transmission % tau_surf(ist,i)*transmission % tau_surf(ist,i) * &
     & auxrad_stream%meanrad_down(ist,i) 

    meanrad_up_ad(i) = meanrad_up_ad(i) + rad_ad % upclear(i)

    meanrad_up_ad(i)      = meanrad_up_ad(i)      + rad_ad % clear(i)

    meanrad_down_ad(i)    = meanrad_down_ad(i)    + rad_ad % clear(i)              * &
     & transmission % tau_surf(ist,i) * transmission % tau_surf(ist,i) * &
     & reflectivity(i) 

    transmission_ad % tau_surf(ist,i) =                                        &
     & transmission_ad % tau_surf(ist,i)                                     + &
     & rad_ad % clear(i)                                                           * &
     & 2._JPRB * transmission % tau_surf(ist,i)*reflectivity(i)              * &
     & auxrad_stream%meanrad_down(ist,i) 

    reflectivity_ad(i) = reflectivity_ad(i) + rad_ad % clear(i)                    * &
     & transmission % tau_surf(ist,i) * transmission % tau_surf(ist,i) * &
     & auxrad_stream%meanrad_down(ist,i) 

  If (.not. rt8_mode) Then !------------new code--------------------------------------------    

    !-----Scattering of the solar beam----------------------------------------------------------

    if(addaerosl.or.addclouds)then
      if(profiles(prof)%addsolar)then
        fac1_3_ad = 0.0_jprb
        fac2_3_ad = 0.0_jprb
        fac3_3_ad = 0.0_jprb
        fac4_3_ad = 0.0_jprb
        fac5_3_ad = 0.0_jprb
        fac6_3_ad = 0.0_jprb
        fac7_3_ad = 0.0_jprb
        if(coef%ss_val_chn(chan)==1)then

          !--------------Downward single scattering of the solar beam-------------------------------

          if(raytracing%pathsat(lev1,prof) /=                                      &
           & raytracing%pathsun(lev1,prof))then 

            if(auxrad_stream%meanrad_down_ref(ist,i)<0._jprb)then
              meanrad_down_ad(i)=0._jprb
            endif

            if(transmission %tau_layer(lev,ist,i)>min_tau)then
             transmission_ad %tau_surf(ist,i)=                                  &
             & transmission_ad %tau_surf(ist,i)                               - &
             & meanrad_down_ad(i)                                             * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac7_3(ist,i)                                    * &
             & (auxrad_stream%fac5_3(ist,i)                                   - &
             & auxrad_stream%fac4_3(ist,i))                                   * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)**2) 

            transmission_ad %tau_layer(lev,ist,i)=                             &
             & transmission_ad %tau_layer(lev,ist,i)                          - &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac7_3(ist,i)                                    * &
             & (auxrad_stream%fac5_3(ist,i)                                   - &
             & auxrad_stream%fac4_3(ist,i))                                   * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)**2                         * &
             & transmission %tau_surf(ist,i))  

            transmission_ad %tausun_layer(lev,ist,i)=                          &
             & transmission_ad %tausun_layer(lev,ist,i)                       + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac7_3(ist,i)                                    * &
             & (auxrad_stream%fac5_3(ist,i)                                   - &
             & auxrad_stream%fac4_3(ist,i))                                   / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            fac4_3_ad                                   = &
             & fac4_3_ad                                 - &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac7_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            fac5_3_ad =                                   &
             & fac5_3_ad                                 + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac7_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i))  

            fac7_3_ad=                                    &
             & fac7_3_ad                                 + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & (auxrad_stream%fac5_3(ist,i)                                   - &
             & auxrad_stream%fac4_3(ist,i))                                   * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            fac2_3_ad=                                    &
             & fac2_3_ad                                 + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac7_3(ist,i)                                    * &
             & (auxrad_stream%fac5_3(ist,i)                                   - &
             & auxrad_stream%fac4_3(ist,i))                                   * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            fac6_3_ad=                                    &
             & fac6_3_ad                                 + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac7_3(ist,i)                                    * &
             & (auxrad_stream%fac5_3(ist,i)                                   - &
             & auxrad_stream%fac4_3(ist,i))                                   * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            raytracing_ad%pathsat(lev1,prof)= raytracing_ad%pathsat(lev1,prof) + &
             & fac7_3_ad                                 * &
             & raytracing%pathsun(lev1,prof)/ &
             & (raytracing%pathsun(lev1,prof)-raytracing%pathsat(lev1,prof))**2 

            raytracing_ad%pathsun(lev1,prof)=raytracing_ad%pathsun(lev1,prof)  - &
             & fac7_3_ad                                 * &
             & raytracing%pathsat(lev1,prof)/ &
             & (raytracing%pathsun(lev1,prof)-raytracing%pathsat(lev1,prof))**2 
            endif
          else

            if(auxrad_stream%meanrad_down_ref(ist,i)<0._jprb)then
              meanrad_down_ad(i)=0._jprb
            endif

            if(transmission %tau_layer(lev,ist,i)>min_tau)then
             transmission_ad %tau_surf(ist,i)=                                  &
             & transmission_ad %tau_surf(ist,i)                               - &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac4_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          * &
             & transmission % odsun_sfrac(ist,i)                              / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)**2) 

            transmission_ad %tau_layer(lev,ist,i)=                             &
             & transmission_ad %tau_layer(lev,ist,i)                          - &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac4_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          * &
             & transmission % odsun_sfrac(ist,i)                              / &
             & (transmission %tau_layer(lev,ist,i)**2                         * &
             & transmission %tau_surf(ist,i)) 

            transmission_ad % odsun_sfrac(ist,i)=                              &
             & transmission_ad % odsun_sfrac(ist,i)                           + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac4_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            transmission_ad %tausun_layer(lev,ist,i)=                          &
             & transmission_ad %tausun_layer(lev,ist,i)                       + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac4_3(ist,i)                                    * &
             & transmission % odsun_sfrac(ist,i)                              / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i))  

            fac4_3_ad=                                    &
             & fac4_3_ad                                 + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          * &
             & transmission % odsun_sfrac(ist,i)                              / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            fac2_3_ad=                                    &
             & fac2_3_ad                                 + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac6_3(ist,i)                                    * &
             & auxrad_stream%fac4_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          * &
             & transmission % odsun_sfrac(ist,i)                              / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 

            fac6_3_ad                                   = &
             & fac6_3_ad                                 + &
             & meanrad_down_ad(i)                                                   * &
             & auxrad_stream%fac2_3(ist,i)                                    * &
             & auxrad_stream%fac4_3(ist,i)                                    * &
             & transmission %tausun_layer(lev,ist,i)                          * &
             & transmission % odsun_sfrac(ist,i)                              / &
             & (transmission %tau_layer(lev,ist,i)                            * &
             & transmission %tau_surf(ist,i)) 
           endif
          endif

          !--------------Upward single scattering of the solar beam---------------------------------
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
          if (pol_id >= 6_jpim )meanrad_up_ad(i) = 0.0_jprb

          transmission_ad % tausun_layer(lev,ist,i)=                          &
           & transmission_ad % tausun_layer(lev,ist,i)+meanrad_up_ad(i)     * &
           & auxrad_stream%fac1_3(ist,i)                                    * &
           & auxrad_stream%fac2_3(ist,i)                                    * &
           & auxrad_stream%fac3_3(ist,i) 

          transmission_ad % tausun_surf(ist,i)=                               &
           & transmission_ad % tausun_surf(ist,i)     -meanrad_up_ad(i)     * &
           & auxrad_stream%fac1_3(ist,i)                                    * &
           & auxrad_stream%fac2_3(ist,i)                                    * &
           & auxrad_stream%fac3_3(ist,i) 

          fac3_3_ad=                                     &
           & fac3_3_ad                                 + &
           & meanrad_up_ad(i)                                                     * &
           & auxrad_stream%fac1_3(ist,i)                                    * &
           & auxrad_stream%fac2_3(ist,i)                                    * &
           & (transmission % tausun_layer(lev,ist,i)                        - &
           & transmission % tausun_surf(ist,i)) 

          fac2_3_ad=                                     &
           & fac2_3_ad                                 + &
           & meanrad_up_ad(i)                                                     * &
           & auxrad_stream%fac1_3(ist,i)                                    * &
           & auxrad_stream%fac3_3(ist,i)                                    * &
           & (transmission % tausun_layer(lev,ist,i)                        - &
           & transmission % tausun_surf(ist,i)) 

          fac1_3_ad=                                     &
           & fac1_3_ad                                 + &
           & meanrad_up_ad(i)                                                     * &
           & auxrad_stream%fac2_3(ist,i)                                    * &
           & auxrad_stream%fac3_3(ist,i)                                    * &
           & (transmission % tausun_layer(lev,ist,i)                        - &
           & transmission % tausun_surf(ist,i)) 

          transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)               = &
           & transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)            + &
           & fac6_3_ad*coef % ss_solar_spectrum(chan)*z4pi_r

          transmission_ad % od_sfrac(ist,i)                                 = &
           & transmission_ad % od_sfrac(ist,i)                              - &
           & fac5_3_ad                                 * &
           & exp(-transmission % od_sfrac(ist,i)) 

          transmission_ad % odsun_sfrac(ist,i)=                               &
           & transmission_ad % odsun_sfrac(ist,i)                           - &
           & fac4_3_ad                                 * &
           & exp(-transmission % odsun_sfrac(ist,i)) 

          raytracing_ad%pathsat(lev,prof)                                        = &
           & raytracing_ad%pathsat(lev,prof)+fac3_3_ad* &
           & raytracing%pathsun(lev,prof)                                        / &
           & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

          raytracing_ad%pathsun(lev,prof)                                        = &
           & raytracing_ad%pathsun(lev,prof)-fac3_3_ad* &
           & raytracing%pathsat(lev,prof)                                        / &
           & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

          transmission_scatt_ir_stream_ad%ssa(ist,i,lev)                    = &
           & transmission_scatt_ir_stream_ad%ssa(ist,i,lev)                 + &
           & fac2_3_ad 

          transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)               = &
           & transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)            + &
           & fac1_3_ad*coef % ss_solar_spectrum(chan)*z4pi_r

        endif
      endif
    endif

    if(transmission % tau_layer(lev,ist,i)>=0._JPRB.and.                       &
     & transmission % tau_surf(ist,i)<0._JPRB)then 

      !        lev = aux_levels(i)
      !meanrad_up_ad     = meanrad_up_ad
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up_ad(i) = 0.0_jprb
      zup_ad(lev,ist,i)  =zup_ad(lev,ist,i)  + &
       & meanrad_up_ad(i) 
      zdown_ad(lev,ist,i)=zdown_ad(lev,ist,i)+ &
       & meanrad_down_ad(i) 
      rad_tmp_ad(i)      = rad_tmp_ad(i) + meanrad_down_ad(i)                  ! cor 28/11

      meanrad_down_ad(i) = 0._JPRB

      ! on peut creer une variable intermediaire pour gagner
      ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)

      If ( transmission % tau_surf(ist,i) > min_tau ) Then
        tau_prod = transmission % tau_layer(lev,ist,i)                       * &
         & transmission % tau_surf(ist,i) 
        meanrad_up_ad(i) = meanrad_up_ad(i) + rad_tmp_ad(i)                        / &
         & tau_prod 
        transmission_ad % tau_layer(lev,ist,i) =                               &
         & transmission_ad % tau_layer(lev,ist,i) - rad_tmp_ad(i)             * &
         & auxrad_stream%meanrad_up(ist,i) *  transmission % tau_surf(ist,i)                / &
         & (tau_prod*tau_prod) 
        transmission_ad % tau_surf(ist,i)      =                               &
         & transmission_ad % tau_surf(ist,i)      - rad_tmp_ad(i)             * &
         & auxrad_stream%meanrad_up(ist,i)*transmission%tau_layer(lev,ist,i)                / &
         & (tau_prod*tau_prod) 
        rad_tmp_ad(i) = 0.0_JPRB
      Else
        rad_tmp_ad(i) = 0.0_JPRB
      End If

      ! on peut creer une variable intermediaire pour gagner
      ! du temps 0.5 * meanrad_up_ad * ( auxrad%surfair(i) + auxrad%layer(lev,i)
      ! rad_surfair_ad(i) est certainement inutile car plus utilise
      rad_surfair_ad(i)   = rad_surfair_ad(i)   + 0.5_JPRB * meanrad_up_ad(i)      * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i) ) 

      rad_layer_ad(lev,i) = rad_layer_ad(lev,i) + 0.5_JPRB * meanrad_up_ad(i)      * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i) ) 

      transmission_ad % tau_layer(lev,ist,i) =                                 &
       & transmission_ad % tau_layer(lev,ist,i) + 0.5_JPRB * meanrad_up_ad(i) * &
       & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

      transmission_ad % tau_surf(ist,i)      =                                 &
       & transmission_ad % tau_surf(ist,i)     - 0.5_JPRB * meanrad_up_ad(i)  * &
       & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

      meanrad_up_ad(i) = 0._JPRB

    else
      if(transmission%od_sfrac(ist,i)<min_od.OR.                               &
       & ((transmission % tau_layer(lev,ist,i)                                 - &
       & transmission % tau_surf(ist,i))<min_od))THEN 
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_ad(i) = 0.0_jprb
        zup_ad(lev,ist,i)=zup_ad(lev,ist,i)  + &
         & meanrad_up_ad(i) 
        zdown_ad(lev,ist,i)=                                      &
         & zdown_ad(lev,ist,i)      + &
         & meanrad_down_ad(i) 
        rad_tmp_ad(i)=rad_tmp_ad(i)+meanrad_down_ad(i)

        rad_tmp_ad(i)     = 0.0_JPRB
        meanrad_up_ad(i)  = 0.0_JPRB
        meanrad_down_ad(i)= 0.0_JPRB

      else

! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_ad(i) = 0.0_jprb
        zup_ad(lev,ist,i)=zup_ad(lev,ist,i)  + &
         & meanrad_up_ad(i) 
        zdown_ad(lev,ist,i)=                                      &
         & zdown_ad(lev,ist,i)      + &
         & meanrad_down_ad(i) 
        rad_tmp_ad(i)=rad_tmp_ad(i)+meanrad_down_ad(i)

        meanrad_down_ad(i)=0._jprb
        IF (transmission % tau_surf(ist,i) > min_tau) THEN
          B1_AD=rad_tmp_ad(i)/(transmission % tau_layer(lev,ist,i)     * &
           & transmission % tau_surf(ist,i)) 
          B3_AD=-rad_tmp_ad(i)/(transmission % tau_layer(lev,ist,i)     * &
           & transmission % tau_surf(ist,i)) 
          B2_AD=rad_tmp_ad(i)/(transmission % tau_surf(ist,i))**2

          transmission_ad % tau_surf(ist,i)=                                   &
           & transmission_ad % tau_surf(ist,i)                                 - &
           & rad_tmp_ad(i)*2*B2_3(ist,i)                         / &
           & (transmission % tau_surf(ist,i))**3 
          transmission_ad % tau_layer(lev,ist,i)=                              &
           & transmission_ad % tau_layer(lev,ist,i)                            - &
           & rad_tmp_ad(i)                                                           * &
           & (B1_3(ist,i)-B3_3(ist,i))       /                                     &
           & (transmission % tau_layer(lev,ist,i)**2                           * &
           & transmission % tau_surf(ist,i)) 

          transmission_ad % tau_surf(ist,i)=                                    &
           & transmission_ad % tau_surf(ist,i)                                 - &
           & rad_tmp_ad(i)                                                    * &
           & (B1_3(ist,i)-B3_3(ist,i))       / &
           & (transmission % tau_layer(lev,ist,i)                              * &
           & transmission % tau_surf(ist,i)**2) 
          rad_tmp_ad(i)=0._JPRB
        ELSE
          B1_AD=0.0_JPRB
          B2_AD=0.0_JPRB
          B3_AD=0.0_JPRB
          rad_tmp_ad(i)=0._JPRB
        ENDIF

        B1_AD=B1_AD+meanrad_up_ad(i)
        B2_AD=B2_AD-meanrad_up_ad(i)
        B3_AD=B3_AD+meanrad_up_ad(i)

        meanrad_up_ad(i)=0._JPRB

        transmission_ad %od_sfrac (ist,i)=                                     &
         & transmission_ad %od_sfrac (ist,i)                                 - &
         & B3_AD*(auxrad%surfair(i)-auxrad%layer(lev,i))                           * &
         & (transmission % tau_layer(lev,ist,i)                              - &
         & transmission % tau_surf(ist,i))                                   / &
         & (transmission %od_sfrac (ist,i)**2) 

        transmission_ad % tau_surf(ist,i)=                                     &
         & transmission_ad % tau_surf(ist,i)-B3_AD                           * &
         & (auxrad%surfair(i)-auxrad%layer(lev,i))                                 / &
         & (transmission %od_sfrac (ist,i)) 

        transmission_ad % tau_layer(lev,ist,i)=                                &
         & transmission_ad % tau_layer(lev,ist,i)                            + &
         & B3_AD*(auxrad%surfair(i)-auxrad%layer(lev,i))                           / &
         & (transmission %od_sfrac (ist,i)) 

        rad_layer_ad(lev,i)=rad_layer_ad(lev,i)-B3_AD                              * &
         & (transmission % tau_layer(lev,ist,i)                              - &
         & transmission % tau_surf(ist,i))                                   / &
         & (transmission %od_sfrac (ist,i)) 

        rad_surfair_ad(i) =rad_surfair_ad(i) +B3_AD                                * &
         & (transmission % tau_layer(lev,ist,i)                              - &
         & transmission % tau_surf(ist,i))                                   / &
         & (transmission %od_sfrac (ist,i)) 

        !           B3_AD=0._JPRB

        transmission_ad % tau_surf(ist,i)=                                     &
         & transmission_ad % tau_surf(ist,i)                                 + &
         & B2_AD*(auxrad%surfair(i)-auxrad%layer(lev,i)) 

        rad_layer_ad(lev,i)=rad_layer_ad(lev,i)-B2_AD                              * &
         & transmission % tau_surf(ist,i) 

        rad_surfair_ad(i)=rad_surfair_ad(i)+B2_AD*transmission % tau_surf(ist,i)

        !           B2_AD=0._JPRB

        transmission_ad % tau_surf(ist,i)=                                     &
         & transmission_ad % tau_surf(ist,i)                                 - &
         & B1_AD*auxrad%layer(lev,i) 

        transmission_ad % tau_layer(lev,ist,i)=                                &
         & transmission_ad % tau_layer(lev,ist,i)                            + &
         & B1_AD*auxrad%layer(lev,i) 

        rad_layer_ad(lev,i)=rad_layer_ad(lev,i)+B1_AD                              * &
         & (transmission % tau_layer(lev,ist,i)                              - &
         & transmission % tau_surf(ist,i)) 

        !           B1_AD=0._JPRB

      endif
    endif
  Else   ! -------------------Old code------------------------------------------------

    !meanrad_up_ad     = meanrad_up_ad
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
    if (pol_id >= 6_jpim ) meanrad_up_ad(i) = 0.0_jprb
    zup_ad(lev,ist,i)   = zup_ad(lev,ist,i)  + &
     & meanrad_up_ad(i) 
    zdown_ad(lev,ist,i) = meanrad_down_ad(i)                                ! RWS
    rad_tmp_ad(i)      = rad_tmp_ad(i) + meanrad_down_ad(i)                 ! cor 28/11

    !RWS meanrad_up_ad(i)   = 0._JPRB
    meanrad_down_ad(i) = 0._JPRB

    ! on peut creer une variable intermediaire pour gagner
    ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)

    If ( transmission % tau_surf(ist,i) > min_tau ) Then
      tau_prod = transmission % tau_layer(lev,ist,i)                         * &
       & transmission % tau_surf(ist,i) 
      meanrad_up_ad(i) = meanrad_up_ad(i) + rad_tmp_ad(i)                          / &
       & tau_prod 
      transmission_ad % tau_layer(lev,ist,i) =                                 &
       & transmission_ad % tau_layer(lev,ist,i) - rad_tmp_ad(i)             * &
       & auxrad_stream%meanrad_up(ist,i)* transmission % tau_surf(ist,i)/(tau_prod*tau_prod) 
      transmission_ad % tau_surf(ist,i)      =                                 &
       & transmission_ad % tau_surf(ist,i)      - rad_tmp_ad(i)             * &
       & auxrad_stream%meanrad_up(ist,i)*transmission%tau_layer(lev,ist,i)/(tau_prod*tau_prod) 
      rad_tmp_ad(i) = 0.0_JPRB
    Else
      rad_tmp_ad(i) = 0.0_JPRB
    End If

    ! on peut creer une variable intermediaire pour gagner
    ! du temps 0.5 * meanrad_up_ad * ( auxrad%surfair(i) + auxrad%layer(lev,i)
    ! rad_surfair_ad(i) est certainement inutile car plus utilise
    rad_surfair_ad(i)   = rad_surfair_ad(i)   + 0.5_JPRB * meanrad_up_ad(i)        * &
     & ( transmission % tau_layer(lev,ist,i)                                - &
     & transmission % tau_surf(ist,i) ) 

    rad_layer_ad(lev,i) = rad_layer_ad(lev,i) + 0.5_JPRB * meanrad_up_ad(i)        * &
     & ( transmission % tau_layer(lev,ist,i)                                - &
     & transmission % tau_surf(ist,i) ) 

    transmission_ad % tau_layer(lev,ist,i) =                                   &
     & transmission_ad % tau_layer(lev,ist,i) + 0.5_JPRB * meanrad_up_ad(i) * &
     & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

    transmission_ad % tau_surf(ist,i)      =                                   &
     & transmission_ad % tau_surf(ist,i)     - 0.5_JPRB * meanrad_up_ad(i)  * &
     & ( auxrad%surfair(i) + auxrad%layer(lev,i) ) 

    meanrad_up_ad(i) = 0._JPRB

  Endif  ! ---------------------------------------------------------------------------
End do

!---------------------------------------------------------------------------------------
!2.2 layers between standard pressure levels
!---------------------------------------------------------------------------------------
!

Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  do ist=ircld%nstream(prof),1,-1
    Do lev = profiles(1) % nlevels, 2, -1
      rad_dwn_ad_chan(i,lev,ist)    = 0._JPRB
      rad_up_ad_chan(i,lev,ist) = 0._JPRB
      if(addaerosl.OR.addclouds)then
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            if(auxrad_stream%down_ref(ist,lev,i)<0._jprb)then
              zdown_ad(lev,ist,i)=0._jprb
            endif
          endif
        endif
      endif
      zup_ad(lev-1,ist,i) = zup_ad(lev-1,ist,i)+&
       & zup_ad(lev,ist,i)
      rad_up_ad_chan(i,lev,ist) = rad_up_ad_chan(i,lev,ist)+zup_ad(lev,ist,i)
      zdown_ad(lev-1,ist,i) = zdown_ad(lev-1,ist,i)+&
       & zdown_ad(lev,ist,i)
      rad_dwn_ad_chan(i,lev,ist) = rad_dwn_ad_chan(i,lev,ist)+zdown_ad(lev,ist,i)
    enddo
  enddo

EndDo

ist=0
#ifdef RTTOV_ARCH_VECTOR
Do lev = profiles(1) % nlevels, 2, -1
  Do i = 1, nchannels
    prof=lprofiles(i)
    chan=channels(i)
#else
Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  Do lev = profiles(1) % nlevels, 2, -1
#endif
    rad_dwn_ad_chan(i,lev,ist)    = 0._JPRB
    rad_up_ad_chan(i,lev,ist) = 0._JPRB
    if(addaerosl.OR.addclouds)then
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          if(auxrad_stream%down_ref(ist,lev,i)<0._jprb)then
            zdown_ad(lev,ist,i)=0._jprb
          endif
        endif
      endif
    endif
    zup_ad(lev-1,ist,i) = zup_ad(lev-1,ist,i)+&
     & zup_ad(lev,ist,i)
    rad_up_ad_chan(i,lev,ist) = rad_up_ad_chan(i,lev,ist)+zup_ad(lev,ist,i)
    zdown_ad(lev-1,ist,i) = zdown_ad(lev-1,ist,i)+&
     & zdown_ad(lev,ist,i)
    rad_dwn_ad_chan(i,lev,ist) = rad_dwn_ad_chan(i,lev,ist)+zdown_ad(lev,ist,i)
  enddo

EndDo

Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  do ist=ircld%nstream(prof),1,-1
!   # nodep 
    Do lev = profiles(1) % nlevels, 2, -1
      If (.not. rt8_mode)then ! New code------------------------------------------------------
        !---Scattering of the solar beam----------------------------------------------------------

        if(addaerosl.OR.addclouds)then
          if(profiles(prof)%addsolar)then
            fac1_2_ad = 0.0_jprb
            fac2_2_ad = 0.0_jprb
            fac3_2_ad = 0.0_jprb
            fac4_2_ad = 0.0_jprb
            fac5_2_ad = 0.0_jprb
            fac6_2_ad = 0.0_jprb
            fac7_2_ad = 0.0_jprb

            if(coef%ss_val_chn(chan)==1)then

              !-------------------Downward single scattering of the solar beam--------------------------

              if(raytracing%pathsat(lev,prof) /=                                     &
               & raytracing%pathsun(lev,prof))then 

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
                transmission_ad %tau_layer(lev,ist,i)=                          &
                 & transmission_ad %tau_layer(lev,ist,i)                       - &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                            * &
                 & auxrad_stream%fac7_2(lev,ist,i)                            * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                           - &
                 & auxrad_stream%fac4_2(lev,ist,i))                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                    / &
                 & (transmission %tau_layer(lev-1,ist,i)                      * &
                 & transmission %tau_layer(lev,ist,i)**2) 

                transmission_ad %tau_layer(lev-1,ist,i)=                        &
                 & transmission_ad %tau_layer(lev-1,ist,i)                     - &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac7_2(lev,ist,i)                             * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                            - &
                 & auxrad_stream%fac4_2(lev,ist,i))                            * &
                 & transmission %tausun_layer(lev-1,ist,i)                     / &
                 & (transmission %tau_layer(lev-1,ist,i)**2                    * &
                 & transmission %tau_layer(lev,ist,i)) 

                transmission_ad %tausun_layer(lev-1,ist,i)=                     &
                 & transmission_ad %tausun_layer(lev-1,ist,i)                  + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac7_2(lev,ist,i)                             * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                            - &
                 & auxrad_stream%fac4_2(lev,ist,i))                            / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac4_2_ad=                             &
                 & fac4_2_ad                          - &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac7_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac5_2_ad=                             &
                 & fac5_2_ad                          + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac7_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac7_2_ad=                             &
                 & fac7_2_ad                          + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                            - &
                 & auxrad_stream%fac4_2(lev,ist,i))                            * &
                 & transmission %tausun_layer(lev-1,ist,i)                     / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac2_2_ad=                             &
                 & fac2_2_ad                          + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac7_2(lev,ist,i)                             * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                            - &
                 & auxrad_stream%fac4_2(lev,ist,i))                            * &
                 & transmission %tausun_layer(lev-1,ist,i)                     / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac6_2_ad=                             &
                 & fac6_2_ad                          + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac7_2(lev,ist,i)                             * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                            - &
                 & auxrad_stream%fac4_2(lev,ist,i))                            * &
                 & transmission %tausun_layer(lev-1,ist,i)                     / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 


                raytracing_ad%pathsat(lev,prof)=raytracing_ad%pathsat(lev,prof)   + &
                 & fac7_2_ad                          * &
                 & raytracing%pathsun(lev,prof)                                     / &
                 & (raytracing%pathsun(lev,prof)-raytracing%pathsat(lev,prof))**2 

                raytracing_ad%pathsun(lev,prof)=raytracing_ad%pathsun(lev,prof)   - &
                 & fac7_2_ad                          * &
                 & raytracing%pathsat(lev,prof)                                     / &
                 & (raytracing%pathsun(lev,prof)-raytracing%pathsat(lev,prof))**2 
               else
                  rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
               endif
              else
              if(transmission %tau_layer(lev,ist,i)>min_tau)then
                transmission_ad %tau_layer(lev,ist,i)=                          &
                 & transmission_ad %tau_layer(lev,ist,i)                       - &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac4_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     * &
                 & transmission % odsun_singlelayer(lev,ist,i)                 / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)**2) 

                transmission_ad %tau_layer(lev-1,ist,i)=                        &
                 & transmission_ad %tau_layer(lev-1,ist,i)                     - &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac4_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     * &
                 & transmission % odsun_singlelayer(lev,ist,i)                 / &
                 & (transmission %tau_layer(lev-1,ist,i)**2                    * &
                 & transmission %tau_layer(lev,ist,i)) 

                transmission_ad % odsun_singlelayer(lev,ist,i)                = &
                 & transmission_ad % odsun_singlelayer(lev,ist,i)              + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac4_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                transmission_ad %tausun_layer(lev-1,ist,i)                    = &
                 & transmission_ad %tausun_layer(lev-1,ist,i)                  + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac4_2(lev,ist,i)                             * &
                 & transmission % odsun_singlelayer(lev,ist,i)                 / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac4_2_ad                            = &
                 & fac4_2_ad                          + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     * &
                 & transmission % odsun_singlelayer(lev,ist,i)                 / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac2_2_ad                            = &
                 & fac2_2_ad                          + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac6_2(lev,ist,i)                             * &
                 & auxrad_stream%fac4_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     * &
                 & transmission % odsun_singlelayer(lev,ist,i)                 / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 

                fac6_2_ad                            = &
                 & fac6_2_ad                          + &
                 & rad_dwn_ad_chan(i,lev,ist)                            * &
                 & auxrad_stream%fac2_2(lev,ist,i)                             * &
                 & auxrad_stream%fac4_2(lev,ist,i)                             * &
                 & transmission %tausun_layer(lev-1,ist,i)                     * &
                 & transmission % odsun_singlelayer(lev,ist,i)                 / &
                 & (transmission %tau_layer(lev-1,ist,i)                       * &
                 & transmission %tau_layer(lev,ist,i)) 
                else
                  rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
                endif
              endif

              !----------------Upward single scattering of the solar beam-------------------------------

              fac1_2_ad=                               &
               & fac1_2_ad                      + &
               & rad_up_ad_chan(i,lev,ist)                   * &
               & auxrad_stream%fac2_2(lev,ist,i)                         * &
               & auxrad_stream%fac3_2(lev,ist,i)                         * &
               & (transmission % tausun_layer(lev-1,ist,i)               - &
               & transmission % tausun_layer(lev,ist,i)) 

              fac2_2_ad=                               &
               & fac2_2_ad                      + &
               & rad_up_ad_chan(i,lev,ist)                   * &
               & auxrad_stream%fac1_2(lev,ist,i)                         * &
               & auxrad_stream%fac3_2(lev,ist,i)                         * &
               & (transmission % tausun_layer(lev-1,ist,i)               - &
               & transmission % tausun_layer(lev,ist,i))  

              fac3_2_ad=                               &
               & fac3_2_ad                      + &
               & rad_up_ad_chan(i,lev,ist)                   * &
               & auxrad_stream%fac1_2(lev,ist,i)                         * &
               & auxrad_stream%fac2_2(lev,ist,i)                         * &
               & (transmission % tausun_layer(lev-1,ist,i)               - &
               & transmission % tausun_layer(lev,ist,i)) 

              transmission_ad % tausun_layer(lev-1,ist,i)=                      &
               & transmission_ad % tausun_layer(lev-1,ist,i)             + &
               & rad_up_ad_chan(i,lev,ist)                   * &
               & auxrad_stream%fac1_2(lev,ist,i)                         * &
               & auxrad_stream%fac2_2(lev,ist,i)                         * &
               & auxrad_stream%fac3_2(lev,ist,i) 

              transmission_ad % tausun_layer(lev,ist,i)=                        &
               & transmission_ad % tausun_layer(lev,ist,i)               - &
               & rad_up_ad_chan(i,lev,ist)                   * &
               & auxrad_stream%fac1_2(lev,ist,i)                         * &
               & auxrad_stream%fac2_2(lev,ist,i)                         * &
               & auxrad_stream%fac3_2(lev,ist,i) 

              transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)             = &
               & transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)     + &
               & fac6_2_ad                      * &
               & coef % ss_solar_spectrum(chan)*z4pi_r

              transmission_ad % od_singlelayer(lev,ist,i)                     = &
               & transmission_ad % od_singlelayer(lev,ist,i)             - &
               & fac5_2_ad                      * &
               & exp(-transmission % od_singlelayer(lev,ist,i)) 


              transmission_ad % odsun_singlelayer(lev,ist,i)                  = &
               & transmission_ad % odsun_singlelayer(lev,ist,i)          - &
               & fac4_2_ad                      * &
               & exp(-transmission % odsun_singlelayer(lev,ist,i)) 

              raytracing_ad%pathsat(lev,prof)                                      = &
               & raytracing_ad%pathsat(lev,prof)                              + &
               & fac3_2_ad                      * &
               & raytracing%pathsun(lev,prof)                                 / &
               & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

              raytracing_ad%pathsun(lev,prof)=raytracing_ad%pathsun(lev,prof)     - &
               & fac3_2_ad                      * &
               & raytracing%pathsat(lev,prof)                                 / &
               & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

              transmission_scatt_ir_stream_ad%ssa(ist,i,lev)                  = &
               & transmission_scatt_ir_stream_ad%ssa(ist,i,lev)          + &
               & fac2_2_ad 

              transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)             = &
               & transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)     + &
               & fac1_2_ad                      * &
               & coef % ss_solar_spectrum(chan)*z4pi_r 

            endiF
          endif
        endif


        if(transmission % tau_layer(lev-1,ist,i)>=0.and.                &
         & transmission % tau_layer(lev,ist,i)<0)then 

          auxrad_stream%meanrad_up_2d(ist,i,lev) = 0.5_JPRB * ( auxrad%layer(lev,i)   + &
           & auxrad%layer(lev-1,i) ) * &
           & ( transmission % tau_layer(lev-1,ist,i)                             - &
           & transmission % tau_layer(lev,ist,i)   ) 

          If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
            ! on peut creer une variable intermediaire pour gagner
            ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)
            tau_prod = transmission % tau_layer(lev,ist,i)                        * &
             & transmission % tau_layer(lev-1,ist,i) 
            rad_up_ad_chan(i,lev,ist)  =rad_up_ad_chan(i,lev,ist)   + rad_dwn_ad_chan(i,lev,ist) / &
             & tau_prod 
            transmission_ad % tau_layer(lev,ist,i)   =                              &
             & transmission_ad % tau_layer(lev,ist,i)   - rad_dwn_ad_chan(i,lev,ist)   * &
             & transmission % tau_layer(lev-1,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)      / &
             & (tau_prod*tau_prod) 
            transmission_ad % tau_layer(lev-1,ist,i) =                              &
             & transmission_ad % tau_layer(lev-1,ist,i) - rad_dwn_ad_chan(i,lev,ist)   * &
             & transmission % tau_layer(lev,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)        / &
             & (tau_prod*tau_prod) 
            rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
          Else
            rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
          End If

          rad_layer_ad(lev,i)   = rad_layer_ad(lev,i)   +rad_up_ad_chan(i,lev,ist)        * &
           & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
           & transmission % tau_layer(lev,ist,i) ) 
          rad_layer_ad(lev-1,i) = rad_layer_ad(lev-1,i) +rad_up_ad_chan(i,lev,ist)        * &
           & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
           & transmission % tau_layer(lev,ist,i) ) 
          transmission_ad % tau_layer(lev-1,ist,i) =                                 &
           & transmission_ad % tau_layer(lev-1,ist,i) +rad_up_ad_chan(i,lev,ist) * &
           & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) ) 
          transmission_ad % tau_layer(lev,ist,i)   =                                 &
           & transmission_ad % tau_layer(lev,ist,i)  -rad_up_ad_chan(i,lev,ist)  * &
           & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) ) 

        else
          if(transmission %od_singlelayer(lev,ist,i)<min_od.OR.                      &
           & (transmission % tau_layer(lev-1,ist,i)                             - &
           & transmission % tau_layer(lev,ist,i))<min_od)THEN 

            rad_dwn_ad_chan(i,lev,ist)= 0.0_JPRB

            rad_up_ad_chan(i,lev,ist)= 0._JPRB
          else     

            If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then

              od_singlelayer_r=1.0_JPRB/transmission %od_singlelayer(lev,ist,i)
              dtau_lay = &
               & (transmission % tau_layer(lev-1,ist,i)               - &
               &  transmission % tau_layer(lev  ,ist,i) ) 
              daux_lay = (auxrad%layer(lev,i)-auxrad%layer(lev-1,i))
              B1_2 = auxrad%layer(lev-1,i)     * &
               & dtau_lay
              B2_2 =                             &
               & daux_lay * &
               & transmission % tau_layer(lev,ist,i) 

              B3_2 =                            &
               & daux_lay     * &
               & dtau_lay     * &
               & od_singlelayer_r
              transmission_ad % tau_layer(lev-1,ist,i)=                              &
               & transmission_ad % tau_layer(lev-1,ist,i)-rad_dwn_ad_chan(i,lev,ist)      * &
               & (B1_2-B3_2)/ &
               & (transmission % tau_layer(lev,ist,i)                               * &
               & transmission % tau_layer(lev-1,ist,i)**2) 

              transmission_ad % tau_layer(lev,ist,i)=                                &
               & transmission_ad % tau_layer(lev,ist,i)-rad_dwn_ad_chan(i,lev,ist)        * &
               & (B1_2-B3_2)/ &
               & (transmission % tau_layer(lev,ist,i)**2                            * &
               & transmission % tau_layer(lev-1,ist,i)) 

              transmission_ad % tau_layer(lev,ist,i) =                               &
               & transmission_ad % tau_layer(lev,ist,i) -rad_dwn_ad_chan(i,lev,ist)*2     * &
               & B2_2                                      / &
               & (transmission % tau_layer(lev,ist,i)**3) 

              B2_AD=rad_dwn_ad_chan(i,lev,ist)/(transmission %tau_layer(lev,ist,i))**2
              B3_AD=-rad_dwn_ad_chan(i,lev,ist)                                           / &
               & (transmission % tau_layer(lev-1,ist,i)                           * &
               & transmission % tau_layer(lev,ist,i)) 
              B1_AD=rad_dwn_ad_chan(i,lev,ist)                                           / &
               & (transmission % tau_layer(lev-1,ist,i)                           * &
               & transmission % tau_layer(lev,ist,i)) 

              rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
            else
              B1_AD=0.0_JPRB
              B2_AD=0.0_JPRB
              B3_AD=0.0_JPRB
              rad_dwn_ad_chan(i,lev,ist) = 0._JPRB 
            endif

            B1_AD=B1_AD+rad_up_ad_chan(i,lev,ist)
            B2_AD=B2_AD-rad_up_ad_chan(i,lev,ist)
            B3_AD=B3_AD+rad_up_ad_chan(i,lev,ist)

            rad_up_ad_chan(i,lev,ist)=0._JPRB

            transmission_ad %od_singlelayer(lev,ist,i)=                              &
             & transmission_ad %od_singlelayer(lev,ist,i)                             - &
             & B3_AD*(auxrad%layer(LEV,I)-auxrad%layer(LEV-1,i))                            * &
             & (transmission % tau_layer(lev-1,ist,i)                              - &
             & transmission % tau_layer(lev,ist,i))/ &
             & (transmission %od_singlelayer(lev,ist,i)**2) 

            transmission_ad % tau_layer(lev,ist,i)=                                  &
             & transmission_ad % tau_layer(lev,ist,i)-B3_AD                       * &
             & (auxrad%layer(LEV,I)-auxrad%layer(LEV-1,I))                              / &
             & (transmission %od_singlelayer(lev,ist,i)) 

            transmission_ad % tau_layer(lev-1,ist,i)=                                &
             & transmission_ad % tau_layer(lev-1,ist,i)+B3_AD                     * &
             & (auxrad%layer(LEV,I)-auxrad%layer(LEV-1,I))                             / &
             & (transmission %od_singlelayer(lev,ist,i)) 

            rad_layer_ad(lev-1,i)=rad_layer_ad(lev-1,i)-B3_AD                            * &
             & (transmission % tau_layer(lev-1,ist,i)                            - &
             & transmission % tau_layer(lev,ist,i))                              / &
             & (transmission %od_singlelayer(lev,ist,i)) 

            rad_layer_ad(lev,i)=rad_layer_ad(lev,i)+B3_AD                                * &
             & (transmission % tau_layer(lev-1,ist,i)                            - &
             & transmission % tau_layer(lev,ist,i))                              / &
             & (transmission %od_singlelayer(lev,ist,i)) 
            !         B3_AD=0._JPRB
            transmission_ad % tau_layer(lev,ist,i)=                                  &
             & transmission_ad % tau_layer(lev,ist,i)                + &
             & B2_AD*(auxrad%layer(LEV,I)-auxrad%layer(LEV-1,I)) 

            rad_layer_ad(lev-1,i)=rad_layer_ad(lev-1,i)                                  - &
             & B2_AD*transmission % tau_layer(lev,ist,i) 

            rad_layer_ad(lev,i)=rad_layer_ad(lev,i)                                      + &
             & B2_AD*transmission % tau_layer(lev,ist,i) 
            !         B2_AD=0._JPRB

            transmission_ad % tau_layer(lev,ist,i)=                                  &
             & transmission_ad % tau_layer(lev,ist,i)-B1_AD*auxrad%layer(LEV-1,I) 

            transmission_ad % tau_layer(lev-1,ist,i)=                                &
             & transmission_ad % tau_layer(lev-1,ist,i)+B1_AD*auxrad%layer(LEV-1,I) 

            rad_layer_ad(lev-1,i)=rad_layer_ad(lev-1,i)                        + &
             & B1_AD*(transmission % tau_layer(lev-1,ist,i)- &
             & transmission % tau_layer(lev,ist,i)) 
            !         B1_AD=0._JPRB        
          endif
        endif
      Else  ! ---------------------------------OLD CODE-----------------------------------
        ! 
        auxrad_stream%meanrad_up_2d(ist,i,lev) = 0.5_JPRB * ( auxrad%layer(lev,i)              + &
         & auxrad%layer(lev-1,i) ) * &
         & ( transmission % tau_layer(lev-1,ist,i)                             - &
         & transmission % tau_layer(lev,ist,i)   ) 

        If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
          ! on peut creer une variable intermediaire pour gagner
          ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)
          tau_prod = transmission % tau_layer(lev,ist,i)                        * &
           & transmission % tau_layer(lev-1,ist,i) 
          rad_up_ad_chan(i,lev,ist)  =rad_up_ad_chan(i,lev,ist)   + rad_dwn_ad_chan(i,lev,ist) / &
           & tau_prod 
          transmission_ad % tau_layer(lev,ist,i)   =                              &
           & transmission_ad % tau_layer(lev,ist,i)   - rad_dwn_ad_chan(i,lev,ist)   * &
           & transmission % tau_layer(lev-1,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)      / &
           & (tau_prod*tau_prod) 
          transmission_ad % tau_layer(lev-1,ist,i) =                              &
           & transmission_ad % tau_layer(lev-1,ist,i) - rad_dwn_ad_chan(i,lev,ist)   * &
           & transmission % tau_layer(lev,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)        / &
           & (tau_prod*tau_prod) 
          rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
        Else
          rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
        End If

        rad_layer_ad(lev,i)   = rad_layer_ad(lev,i)   +rad_up_ad_chan(i,lev,ist)        * &
         & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
         & transmission % tau_layer(lev,ist,i) ) 
        rad_layer_ad(lev-1,i) = rad_layer_ad(lev-1,i) +rad_up_ad_chan(i,lev,ist)        * &
         & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
         & transmission % tau_layer(lev,ist,i) ) 
        transmission_ad % tau_layer(lev-1,ist,i) =                                 &
         & transmission_ad % tau_layer(lev-1,ist,i) +rad_up_ad_chan(i,lev,ist) * &
         & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) ) 
        transmission_ad % tau_layer(lev,ist,i)   =                                 &
         & transmission_ad % tau_layer(lev,ist,i)  -rad_up_ad_chan(i,lev,ist)  * &
         & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) )  
      ENDIF ! ----------------------------------------------------------------------------

    Enddo
  End Do
End Do

ist=0
#ifdef RTTOV_ARCH_VECTOR
Do lev = profiles(1) % nlevels, 2, -1
!    # nodep
  Do i = 1, nchannels
    prof=lprofiles(i)
    chan=channels(i)
#else
Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  Do lev = profiles(1) % nlevels, 2, -1
#endif
    If (.not. rt8_mode)then ! New code------------------------------------------------------
      !---Scattering of the solar beam----------------------------------------------------------

      if(addaerosl.OR.addclouds)then
        if(profiles(prof)%addsolar)then
          fac1_2_ad = 0.0_jprb
          fac2_2_ad = 0.0_jprb
          fac3_2_ad = 0.0_jprb
          fac4_2_ad = 0.0_jprb
          fac5_2_ad = 0.0_jprb
          fac6_2_ad = 0.0_jprb
          fac7_2_ad = 0.0_jprb

          if(coef%ss_val_chn(chan)==1)then

            !-------------------Downward single scattering of the solar beam--------------------------

            if(raytracing%pathsat(lev,prof) /=                                     &
             & raytracing%pathsun(lev,prof))then 

             if(transmission %tau_layer(lev,ist,i)>min_tau)then
              transmission_ad %tau_layer(lev,ist,i)=                          &
               & transmission_ad %tau_layer(lev,ist,i)                       - &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                            * &
               & auxrad_stream%fac7_2(lev,ist,i)                            * &
               & (auxrad_stream%fac5_2(lev,ist,i)                           - &
               & auxrad_stream%fac4_2(lev,ist,i))                           * &
               & transmission %tausun_layer(lev-1,ist,i)                    / &
               & (transmission %tau_layer(lev-1,ist,i)                      * &
               & transmission %tau_layer(lev,ist,i)**2) 

              transmission_ad %tau_layer(lev-1,ist,i)=                        &
               & transmission_ad %tau_layer(lev-1,ist,i)                     - &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac7_2(lev,ist,i)                             * &
               & (auxrad_stream%fac5_2(lev,ist,i)                            - &
               & auxrad_stream%fac4_2(lev,ist,i))                            * &
               & transmission %tausun_layer(lev-1,ist,i)                     / &
               & (transmission %tau_layer(lev-1,ist,i)**2                    * &
               & transmission %tau_layer(lev,ist,i)) 

              transmission_ad %tausun_layer(lev-1,ist,i)=                     &
               & transmission_ad %tausun_layer(lev-1,ist,i)                  + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac7_2(lev,ist,i)                             * &
               & (auxrad_stream%fac5_2(lev,ist,i)                            - &
               & auxrad_stream%fac4_2(lev,ist,i))                            / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac4_2_ad=                             &
               & fac4_2_ad                          - &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac7_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac5_2_ad=                             &
               & fac5_2_ad                          + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac7_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac7_2_ad=                             &
               & fac7_2_ad                          + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & (auxrad_stream%fac5_2(lev,ist,i)                            - &
               & auxrad_stream%fac4_2(lev,ist,i))                            * &
               & transmission %tausun_layer(lev-1,ist,i)                     / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac2_2_ad=                             &
               & fac2_2_ad                          + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac7_2(lev,ist,i)                             * &
               & (auxrad_stream%fac5_2(lev,ist,i)                            - &
               & auxrad_stream%fac4_2(lev,ist,i))                            * &
               & transmission %tausun_layer(lev-1,ist,i)                     / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac6_2_ad=                             &
               & fac6_2_ad                          + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac7_2(lev,ist,i)                             * &
               & (auxrad_stream%fac5_2(lev,ist,i)                            - &
               & auxrad_stream%fac4_2(lev,ist,i))                            * &
               & transmission %tausun_layer(lev-1,ist,i)                     / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 


              raytracing_ad%pathsat(lev,prof)=raytracing_ad%pathsat(lev,prof)   + &
               & fac7_2_ad                          * &
               & raytracing%pathsun(lev,prof)                                     / &
               & (raytracing%pathsun(lev,prof)-raytracing%pathsat(lev,prof))**2 

              raytracing_ad%pathsun(lev,prof)=raytracing_ad%pathsun(lev,prof)   - &
               & fac7_2_ad                          * &
               & raytracing%pathsat(lev,prof)                                     / &
               & (raytracing%pathsun(lev,prof)-raytracing%pathsat(lev,prof))**2 
             else
                rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
             endif
            else
              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              transmission_ad %tau_layer(lev,ist,i)=                          &
               & transmission_ad %tau_layer(lev,ist,i)                       - &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac4_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     * &
               & transmission % odsun_singlelayer(lev,ist,i)                 / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)**2) 

              transmission_ad %tau_layer(lev-1,ist,i)=                        &
               & transmission_ad %tau_layer(lev-1,ist,i)                     - &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac4_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     * &
               & transmission % odsun_singlelayer(lev,ist,i)                 / &
               & (transmission %tau_layer(lev-1,ist,i)**2                    * &
               & transmission %tau_layer(lev,ist,i)) 

              transmission_ad % odsun_singlelayer(lev,ist,i)                = &
               & transmission_ad % odsun_singlelayer(lev,ist,i)              + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac4_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              transmission_ad %tausun_layer(lev-1,ist,i)                    = &
               & transmission_ad %tausun_layer(lev-1,ist,i)                  + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac4_2(lev,ist,i)                             * &
               & transmission % odsun_singlelayer(lev,ist,i)                 / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac4_2_ad                            = &
               & fac4_2_ad                          + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     * &
               & transmission % odsun_singlelayer(lev,ist,i)                 / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac2_2_ad                            = &
               & fac2_2_ad                          + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac6_2(lev,ist,i)                             * &
               & auxrad_stream%fac4_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     * &
               & transmission % odsun_singlelayer(lev,ist,i)                 / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 

              fac6_2_ad                            = &
               & fac6_2_ad                          + &
               & rad_dwn_ad_chan(i,lev,ist)                            * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac4_2(lev,ist,i)                             * &
               & transmission %tausun_layer(lev-1,ist,i)                     * &
               & transmission % odsun_singlelayer(lev,ist,i)                 / &
               & (transmission %tau_layer(lev-1,ist,i)                       * &
               & transmission %tau_layer(lev,ist,i)) 
             else
                rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
             endif
            endif

            !----------------Upward single scattering of the solar beam-------------------------------

            fac1_2_ad=                               &
             & fac1_2_ad                      + &
             & rad_up_ad_chan(i,lev,ist)                   * &
             & auxrad_stream%fac2_2(lev,ist,i)                         * &
             & auxrad_stream%fac3_2(lev,ist,i)                         * &
             & (transmission % tausun_layer(lev-1,ist,i)               - &
             & transmission % tausun_layer(lev,ist,i)) 

            fac2_2_ad=                               &
             & fac2_2_ad                      + &
             & rad_up_ad_chan(i,lev,ist)                   * &
             & auxrad_stream%fac1_2(lev,ist,i)                         * &
             & auxrad_stream%fac3_2(lev,ist,i)                         * &
             & (transmission % tausun_layer(lev-1,ist,i)               - &
             & transmission % tausun_layer(lev,ist,i))  

            fac3_2_ad=                               &
             & fac3_2_ad                      + &
             & rad_up_ad_chan(i,lev,ist)                   * &
             & auxrad_stream%fac1_2(lev,ist,i)                         * &
             & auxrad_stream%fac2_2(lev,ist,i)                         * &
             & (transmission % tausun_layer(lev-1,ist,i)               - &
             & transmission % tausun_layer(lev,ist,i)) 

            transmission_ad % tausun_layer(lev-1,ist,i)=                      &
             & transmission_ad % tausun_layer(lev-1,ist,i)             + &
             & rad_up_ad_chan(i,lev,ist)                   * &
             & auxrad_stream%fac1_2(lev,ist,i)                         * &
             & auxrad_stream%fac2_2(lev,ist,i)                         * &
             & auxrad_stream%fac3_2(lev,ist,i) 

            transmission_ad % tausun_layer(lev,ist,i)=                        &
             & transmission_ad % tausun_layer(lev,ist,i)               - &
             & rad_up_ad_chan(i,lev,ist)                   * &
             & auxrad_stream%fac1_2(lev,ist,i)                         * &
             & auxrad_stream%fac2_2(lev,ist,i)                         * &
             & auxrad_stream%fac3_2(lev,ist,i) 

            transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)             = &
             & transmission_scatt_ir_stream_ad%azphacdo(ist,i,lev)     + &
             & fac6_2_ad                      * &
             & coef % ss_solar_spectrum(chan)*z4pi_r

            transmission_ad % od_singlelayer(lev,ist,i)                     = &
             & transmission_ad % od_singlelayer(lev,ist,i)             - &
             & fac5_2_ad                      * &
             & exp(-transmission % od_singlelayer(lev,ist,i)) 


            transmission_ad % odsun_singlelayer(lev,ist,i)                  = &
             & transmission_ad % odsun_singlelayer(lev,ist,i)          - &
             & fac4_2_ad                      * &
             & exp(-transmission % odsun_singlelayer(lev,ist,i)) 

            raytracing_ad%pathsat(lev,prof)                                      = &
             & raytracing_ad%pathsat(lev,prof)                              + &
             & fac3_2_ad                      * &
             & raytracing%pathsun(lev,prof)                                 / &
             & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

            raytracing_ad%pathsun(lev,prof)=raytracing_ad%pathsun(lev,prof)     - &
             & fac3_2_ad                      * &
             & raytracing%pathsat(lev,prof)                                 / &
             & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

            transmission_scatt_ir_stream_ad%ssa(ist,i,lev)                  = &
             & transmission_scatt_ir_stream_ad%ssa(ist,i,lev)          + &
             & fac2_2_ad 

            transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)             = &
             & transmission_scatt_ir_stream_ad%azphacup(ist,i,lev)     + &
             & fac1_2_ad                      * &
             & coef % ss_solar_spectrum(chan)*z4pi_r 

          endiF
        endif
      endif

      if(transmission % tau_layer(lev-1,ist,i)>=0.and.                &
       & transmission % tau_layer(lev,ist,i)<0)then 

        auxrad_stream%meanrad_up_2d(ist,i,lev) = 0.5_JPRB * ( auxrad%layer(lev,i)   + &
         & auxrad%layer(lev-1,i) ) * &
         & ( transmission % tau_layer(lev-1,ist,i)                             - &
         & transmission % tau_layer(lev,ist,i)   ) 

        If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
          ! on peut creer une variable intermediaire pour gagner
          ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)
          tau_prod = transmission % tau_layer(lev,ist,i)                        * &
           & transmission % tau_layer(lev-1,ist,i) 
          rad_up_ad_chan(i,lev,ist)  =rad_up_ad_chan(i,lev,ist)   + rad_dwn_ad_chan(i,lev,ist) / &
           & tau_prod 
          transmission_ad % tau_layer(lev,ist,i)   =                              &
           & transmission_ad % tau_layer(lev,ist,i)   - rad_dwn_ad_chan(i,lev,ist)   * &
           & transmission % tau_layer(lev-1,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)      / &
           & (tau_prod*tau_prod) 
          transmission_ad % tau_layer(lev-1,ist,i) =                              &
           & transmission_ad % tau_layer(lev-1,ist,i) - rad_dwn_ad_chan(i,lev,ist)   * &
           & transmission % tau_layer(lev,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)        / &
           & (tau_prod*tau_prod) 
          rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
        Else
          rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
        End If

        rad_layer_ad(lev,i)   = rad_layer_ad(lev,i)   +rad_up_ad_chan(i,lev,ist)        * &
         & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
         & transmission % tau_layer(lev,ist,i) ) 
        rad_layer_ad(lev-1,i) = rad_layer_ad(lev-1,i) +rad_up_ad_chan(i,lev,ist)        * &
         & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
         & transmission % tau_layer(lev,ist,i) ) 
        transmission_ad % tau_layer(lev-1,ist,i) =                                 &
         & transmission_ad % tau_layer(lev-1,ist,i) +rad_up_ad_chan(i,lev,ist) * &
         & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) ) 
        transmission_ad % tau_layer(lev,ist,i)   =                                 &
         & transmission_ad % tau_layer(lev,ist,i)  -rad_up_ad_chan(i,lev,ist)  * &
         & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) ) 

      else
        if(transmission %od_singlelayer(lev,ist,i)<min_od.OR.                      &
         & (transmission % tau_layer(lev-1,ist,i)                             - &
         & transmission % tau_layer(lev,ist,i))<min_od)THEN 

          rad_dwn_ad_chan(i,lev,ist)= 0.0_JPRB

          rad_up_ad_chan(i,lev,ist)= 0._JPRB
        else     

          If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then

            od_singlelayer_r=1.0_JPRB/transmission %od_singlelayer(lev,ist,i)
            dtau_lay = &
             & (transmission % tau_layer(lev-1,ist,i)               - &
             &  transmission % tau_layer(lev  ,ist,i) ) 
            daux_lay = (auxrad%layer(lev,i)-auxrad%layer(lev-1,i))
            B1_2 = auxrad%layer(lev-1,i)     * &
             & dtau_lay
            B2_2 =                             &
             & daux_lay * &
             & transmission % tau_layer(lev,ist,i) 

            B3_2 =                            &
             & daux_lay     * &
             & dtau_lay     * &
             & od_singlelayer_r
            transmission_ad % tau_layer(lev-1,ist,i)=                              &
             & transmission_ad % tau_layer(lev-1,ist,i)-rad_dwn_ad_chan(i,lev,ist)      * &
             & (B1_2-B3_2)/ &
             & (transmission % tau_layer(lev,ist,i)                               * &
             & transmission % tau_layer(lev-1,ist,i)**2) 

            transmission_ad % tau_layer(lev,ist,i)=                                &
             & transmission_ad % tau_layer(lev,ist,i)-rad_dwn_ad_chan(i,lev,ist)        * &
             & (B1_2-B3_2)/ &
             & (transmission % tau_layer(lev,ist,i)**2                            * &
             & transmission % tau_layer(lev-1,ist,i)) 

            transmission_ad % tau_layer(lev,ist,i) =                               &
             & transmission_ad % tau_layer(lev,ist,i) -rad_dwn_ad_chan(i,lev,ist)*2     * &
             & B2_2                                      / &
             & (transmission % tau_layer(lev,ist,i)**3) 

            B2_AD=rad_dwn_ad_chan(i,lev,ist)/(transmission %tau_layer(lev,ist,i))**2
            B3_AD=-rad_dwn_ad_chan(i,lev,ist)                                           / &
             & (transmission % tau_layer(lev-1,ist,i)                           * &
             & transmission % tau_layer(lev,ist,i)) 
            B1_AD=rad_dwn_ad_chan(i,lev,ist)                                           / &
             & (transmission % tau_layer(lev-1,ist,i)                           * &
             & transmission % tau_layer(lev,ist,i)) 

            rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
          else
            B1_AD=0.0_JPRB
            B2_AD=0.0_JPRB
            B3_AD=0.0_JPRB
            rad_dwn_ad_chan(i,lev,ist) = 0._JPRB 
          endif

          B1_AD=B1_AD+rad_up_ad_chan(i,lev,ist)
          B2_AD=B2_AD-rad_up_ad_chan(i,lev,ist)
          B3_AD=B3_AD+rad_up_ad_chan(i,lev,ist)

          rad_up_ad_chan(i,lev,ist)=0._JPRB

          transmission_ad %od_singlelayer(lev,ist,i)=                              &
           & transmission_ad %od_singlelayer(lev,ist,i)                             - &
           & B3_AD*(auxrad%layer(LEV,I)-auxrad%layer(LEV-1,i))                            * &
           & (transmission % tau_layer(lev-1,ist,i)                              - &
           & transmission % tau_layer(lev,ist,i))/ &
           & (transmission %od_singlelayer(lev,ist,i)**2) 

          transmission_ad % tau_layer(lev,ist,i)=                                  &
           & transmission_ad % tau_layer(lev,ist,i)-B3_AD                       * &
           & (auxrad%layer(LEV,I)-auxrad%layer(LEV-1,I))                              / &
           & (transmission %od_singlelayer(lev,ist,i)) 

          transmission_ad % tau_layer(lev-1,ist,i)=                                &
           & transmission_ad % tau_layer(lev-1,ist,i)+B3_AD                     * &
           & (auxrad%layer(LEV,I)-auxrad%layer(LEV-1,I))                             / &
           & (transmission %od_singlelayer(lev,ist,i)) 

          rad_layer_ad(lev-1,i)=rad_layer_ad(lev-1,i)-B3_AD                            * &
           & (transmission % tau_layer(lev-1,ist,i)                            - &
           & transmission % tau_layer(lev,ist,i))                              / &
           & (transmission %od_singlelayer(lev,ist,i)) 

          rad_layer_ad(lev,i)=rad_layer_ad(lev,i)+B3_AD                                * &
           & (transmission % tau_layer(lev-1,ist,i)                            - &
           & transmission % tau_layer(lev,ist,i))                              / &
           & (transmission %od_singlelayer(lev,ist,i)) 
          !         B3_AD=0._JPRB
          transmission_ad % tau_layer(lev,ist,i)=                                  &
           & transmission_ad % tau_layer(lev,ist,i)                + &
           & B2_AD*(auxrad%layer(LEV,I)-auxrad%layer(LEV-1,I)) 

          rad_layer_ad(lev-1,i)=rad_layer_ad(lev-1,i)                                  - &
           & B2_AD*transmission % tau_layer(lev,ist,i) 

          rad_layer_ad(lev,i)=rad_layer_ad(lev,i)                                      + &
           & B2_AD*transmission % tau_layer(lev,ist,i) 
          !         B2_AD=0._JPRB

          transmission_ad % tau_layer(lev,ist,i)=                                  &
           & transmission_ad % tau_layer(lev,ist,i)-B1_AD*auxrad%layer(LEV-1,I) 

          transmission_ad % tau_layer(lev-1,ist,i)=                                &
           & transmission_ad % tau_layer(lev-1,ist,i)+B1_AD*auxrad%layer(LEV-1,I) 

          rad_layer_ad(lev-1,i)=rad_layer_ad(lev-1,i)                        + &
           & B1_AD*(transmission % tau_layer(lev-1,ist,i)- &
           & transmission % tau_layer(lev,ist,i)) 
          !         B1_AD=0._JPRB        
        endif
      endif
    Else  ! ---------------------------------OLD CODE-----------------------------------
      ! 
      auxrad_stream%meanrad_up_2d(ist,i,lev) = 0.5_JPRB * ( auxrad%layer(lev,i)              + &
       & auxrad%layer(lev-1,i) ) * &
       & ( transmission % tau_layer(lev-1,ist,i)                             - &
       & transmission % tau_layer(lev,ist,i)   ) 

      If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
        ! on peut creer une variable intermediaire pour gagner
        ! du temps rad_tmp_ad * meanrad_up / (tau_prod*tau_prod)
        tau_prod = transmission % tau_layer(lev,ist,i)                        * &
         & transmission % tau_layer(lev-1,ist,i) 
        rad_up_ad_chan(i,lev,ist)  =rad_up_ad_chan(i,lev,ist)   + rad_dwn_ad_chan(i,lev,ist) / &
         & tau_prod 
        transmission_ad % tau_layer(lev,ist,i)   =                              &
         & transmission_ad % tau_layer(lev,ist,i)   - rad_dwn_ad_chan(i,lev,ist)   * &
         & transmission % tau_layer(lev-1,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)      / &
         & (tau_prod*tau_prod) 
        transmission_ad % tau_layer(lev-1,ist,i) =                              &
         & transmission_ad % tau_layer(lev-1,ist,i) - rad_dwn_ad_chan(i,lev,ist)   * &
         & transmission % tau_layer(lev,ist,i) * auxrad_stream%meanrad_up_2d(ist,i,lev)        / &
         & (tau_prod*tau_prod) 
        rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
      Else
        rad_dwn_ad_chan(i,lev,ist) = 0._JPRB
      End If

      rad_layer_ad(lev,i)   = rad_layer_ad(lev,i)   +rad_up_ad_chan(i,lev,ist)        * &
       & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
       & transmission % tau_layer(lev,ist,i) ) 
      rad_layer_ad(lev-1,i) = rad_layer_ad(lev-1,i) +rad_up_ad_chan(i,lev,ist)        * &
       & 0.5_JPRB * ( transmission % tau_layer(lev-1,ist,i)                 - &
       & transmission % tau_layer(lev,ist,i) ) 
      transmission_ad % tau_layer(lev-1,ist,i) =                                 &
       & transmission_ad % tau_layer(lev-1,ist,i) +rad_up_ad_chan(i,lev,ist) * &
       & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) ) 
      transmission_ad % tau_layer(lev,ist,i)   =                                 &
       & transmission_ad % tau_layer(lev,ist,i)  -rad_up_ad_chan(i,lev,ist)  * &
       & 0.5_JPRB * ( auxrad%layer(lev,i) + auxrad%layer(lev-1,i) )  
    ENDIF ! ----------------------------------------------------------------------------

  Enddo
End Do

!2.1 layer above top pressure level
!----------------------------------
!

Do i=1,nchannels
  prof=lprofiles(i)
  chan=channels(i)
  do ist=ircld%nstream(prof),1,-1

    If(.not. rt8_mode)Then !-------------New code----------------------------------------------

      !---Scattering of the solar beam--------------------------------------------------
      if(addaerosl.or.addclouds)then
        if(profiles(prof)%addsolar)then
          fac1_1_ad = 0.0_jprb
          fac2_1_ad = 0.0_jprb
          fac3_1_ad = 0.0_jprb
          fac4_1_ad = 0.0_jprb
          fac5_1_ad = 0.0_jprb
          fac6_1_ad = 0.0_jprb
          fac7_1_ad = 0.0_jprb

          if(coef%ss_val_chn(chan)==1)then

            !-------------Downward single scattering of the solar beam--------------------------------

            if(raytracing%pathsat(1,prof)/=raytracing%pathsun(1,prof))then

              if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
                zdown_ad(1,ist,i)=0._jprb
              endif

              transmission_ad %tau_layer(1,ist,i)                              = &
               & transmission_ad %tau_layer(1,ist,i)                            - &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC6_1(IST,i)                                    * &
               & auxrad_stream%FAC2_1(IST,i)                                    * &
               & auxrad_stream%FAC7_1(IST,i)                                    * &
               & (auxrad_stream%fac5_1(ist,i)                                   - &
               & auxrad_stream%fac4_1(ist,i))                                   / &
               & transmission %tau_layer(1,ist,i)**2 

              fac4_1_ad                                   = &
               & fac4_1_ad                                 - &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC6_1(IST,i)                                    * &
               & auxrad_stream%FAC2_1(IST,i)                                    * &
               & auxrad_stream%FAC7_1(IST,i)                                    / &
               & transmission %tau_layer(1,ist,i) 

              fac5_1_ad                                   = &
               & fac5_1_ad                                 + &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC6_1(IST,i)                                    * &
               & auxrad_stream%FAC2_1(IST,i)                                    * &
               & auxrad_stream%FAC7_1(IST,i)                                    / &
               & transmission %tau_layer(1,ist,i) 

              fac7_1_ad                                    = &
               & fac7_1_ad                                  + &
               & zdown_ad(1,ist,i)                                  * &
               & auxrad_stream%FAC6_1(IST,i)                                     * &
               & auxrad_stream%FAC2_1(IST,i)                                     * &
               & (auxrad_stream%fac5_1(ist,i)                                    - &
               & auxrad_stream%fac4_1(ist,i))                                    / &
               & transmission %tau_layer(1,ist,i) 

              fac2_1_ad                                    = &
               & fac2_1_ad                                  + &
               & zdown_ad(1,ist,i)                                  * &
               & auxrad_stream%FAC6_1(IST,i)                                     * &
               & auxrad_stream%FAC7_1(IST,i)                                     * &
               & (auxrad_stream%fac5_1(ist,i)                                    - &
               & auxrad_stream%fac4_1(ist,i))                                    / &
               & transmission %tau_layer(1,ist,i) 

              fac6_1_ad                                    = &
               & fac6_1_ad                                  + &
               & zdown_ad(1,ist,i)                                  * &
               & auxrad_stream%FAC2_1(IST,i)                                     * &
               & auxrad_stream%FAC7_1(IST,i)                                     * &
               & (auxrad_stream%fac5_1(ist,i)                                    - &
               & auxrad_stream%fac4_1(ist,i))                                    / &
               & transmission %tau_layer(1,ist,i) 

              raytracing_ad%pathsat(1,prof)=raytracing_ad%pathsat(1,prof)           + &
               & fac7_1_ad*raytracing%pathsun(1,prof)      / &
               & (raytracing%pathsun(1,prof)-raytracing%pathsat(1,prof))**2 

              raytracing_ad%pathsun(1,prof)=raytracing_ad%pathsun(1,prof)           - &
               & fac7_1_ad*raytracing%pathsat(1,prof)      / &
               & (raytracing%pathsun(1,prof)-raytracing%pathsat(1,prof))**2  

            else

              if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
                zdown_ad(1,ist,i)=0._jprb
              endif

              transmission_ad %tau_layer(1,ist,i)=                               &
               & transmission_ad %tau_layer(1,ist,i)                            - &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC6_1(IST,i)                                    * &
               & auxrad_stream%FAC2_1(IST,i)                                    * &
               & auxrad_stream%FAC4_1(IST,i)                                    * &
               & transmission % odsun_singlelayer(1,ist,i)                      / &
               & transmission %tau_layer(1,ist,i)**2 

              transmission_ad % odsun_singlelayer(1,ist,i)                     = &
               & transmission_ad % odsun_singlelayer(1,ist,i)                   + &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC6_1(IST,i)                                    * &
               & auxrad_stream%FAC2_1(IST,i)                                    * &
               & auxrad_stream%FAC4_1(IST,i)                                    / &
               & transmission %tau_layer(1,ist,i) 

              fac4_1_ad=                                    &
               & fac4_1_ad                                 + &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC6_1(IST,i)                                    * &
               & auxrad_stream%FAC2_1(IST,i)                                    * &
               & transmission % odsun_singlelayer(1,ist,i)                      / &
               & transmission %tau_layer(1,ist,i) 

              fac2_1_ad=                                    &
               & fac2_1_ad                                 + &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC6_1(IST,i)                                    * &
               & auxrad_stream%FAC4_1(IST,i)                                    * &
               & transmission % odsun_singlelayer(1,ist,i)                      / &
               & transmission %tau_layer(1,ist,i) 

              fac6_1_ad=                                    &
               & fac6_1_ad                                 + &
               & zdown_ad(1,ist,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                    * &
               & auxrad_stream%FAC4_1(IST,i)                                    * &
               & transmission % odsun_singlelayer(1,ist,i)                      / &
               & transmission %tau_layer(1,ist,i)  

            endif

            !-------------Upward single scattering of the solar beam----------------------------------

            fac1_1_ad=fac1_1_ad+ &
             & zup_ad(1,ist,i)                                   * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC3_1(IST,i)                                    * &
             & (1-transmission % tausun_layer(1,ist,i)) 

            fac2_1_ad=fac2_1_ad+ &
             & zup_ad(1,ist,i)                                   * &
             & auxrad_stream%FAC1_1(IST,i)                                    * &
             & auxrad_stream%FAC3_1(IST,i)                                    * &
             & (1-transmission % tausun_layer(1,ist,i)) 

            fac3_1_ad=fac3_1_ad+ &
             & zup_ad(1,ist,i)                                   * &
             & auxrad_stream%FAC1_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & (1-transmission % tausun_layer(1,ist,i)) 

            transmission_ad % tausun_layer(1,ist,i)=                             &
             & transmission_ad % tausun_layer(1,ist,i)                        - &
             & zup_ad(1,ist,i)                                   * &
             & auxrad_stream%FAC1_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC3_1(IST,i) 

            transmission_scatt_ir_stream_ad%azphacdo(ist,i,1)=                   &
             & transmission_scatt_ir_stream_ad%azphacdo(ist,i,1)              + &
             & fac6_1_ad                                 * &
             & coef % ss_solar_spectrum(chan)*z4pi_r

            transmission_ad % od_singlelayer(1,ist,i)=                           &
             & transmission_ad % od_singlelayer(1,ist,i)                      - &
             & fac5_1_ad                                 * &
             & exp(-transmission % od_singlelayer(1,ist,i)) 

            transmission_ad % odsun_singlelayer(1,ist,i)=                        &
             & transmission_ad % odsun_singlelayer(1,ist,i)                   - &
             & fac4_1_ad                                 * &
             & EXP(-transmission % odsun_singlelayer(1,ist,i)) 

            raytracing_ad%pathsat(1,prof)=raytracing_ad%pathsat(1,prof)            + &
             & fac3_1_ad*raytracing%pathsun(1,prof)     / &
             & (raytracing%pathsun(1,prof)+raytracing%pathsat(1,prof))**2 

            raytracing_ad%pathsun(1,prof)=raytracing_ad%pathsun(1,prof)            - &
             & fac3_1_ad*raytracing%pathsat(1,prof)     / &
             & (raytracing%pathsun(1,prof)+raytracing%pathsat(1,prof))**2 

            transmission_scatt_ir_stream_ad%ssa(ist,i,1)=                        &
             & transmission_scatt_ir_stream_ad%ssa(ist,i,1)                   + &
             & fac2_1_ad 

            transmission_scatt_ir_stream_ad%azphacup(ist,i,1)                  = &
             & transmission_scatt_ir_stream_ad%azphacup(ist,i,1)               + &
             & fac1_1_ad                                  * &
             & coef % ss_solar_spectrum(chan)*z4pi_r

          endif
        endif
      endif

      if(transmission %od_singlelayer(1,ist,i)<min_od.OR.                            &
       & ((1-transmission % tau_layer(1,ist,i))<min_od))then 
        zup_ad(1,ist,i)   =0._JPRB
        zdown_ad(1,ist,i) =0._JPRB
      else
        B1_1 = auxrad%layer(1,i)                   * &
         & (1.-transmission % tau_layer(1,ist,i)) 
        B2_1 = 0.
        B3_1 = 0.
        transmission_ad % tau_layer(1,ist,i)=                                        &
         & transmission_ad % tau_layer(1,ist,i)                           - &
         & zdown_ad(1,ist,i)                                 * &
         & (B1_1+B2_1-B3_1)                                / &
         & transmission % tau_layer(1,ist,i)**2 
        B3_AD=-zdown_ad(1,ist,i)                                 / &
         & transmission % tau_layer(1,ist,i) 
        B2_AD=zdown_ad(1,ist,i)                                 / &
         & transmission % tau_layer(1,ist,i) 
        B1_AD=zdown_ad(1,ist,i)                                 / &
         & transmission % tau_layer(1,ist,i) 
        B1_AD=B1_AD+zup_ad(1,ist,i)
        B2_AD=B2_AD-zup_ad(1,ist,i)
        B3_AD=B3_AD+zup_ad(1,ist,i)

!       B3_ad=0._JPRB
!       B2_ad=0._JPRB

        rad_layer_ad(1,i)=rad_layer_ad(1,i)+B1_AD                                        * &
         & (1.-transmission % tau_layer(1,ist,i)) 

        transmission_ad % tau_layer(1,ist,i)=                                        &
         & transmission_ad % tau_layer(1,ist,i)                     - &
         & B1_AD*auxrad%layer(1,i) 
!       B1_AD=0._JPRB
        !      zup_ad(1,ist,i)   =0._JPRB
        !      zdown_ad(1,ist,i) =0._JPRB   
      endif

    Else  !------------Old Code------------------------------------------------------------

      zup_ad(1,ist,i)    = zup_ad(1,ist,i)         + &
       & zdown_ad(1,ist,i)                                          / &
       & transmission % tau_layer(1,ist,i) 
      transmission_ad % tau_layer(1,ist,i) =                                         &
       & transmission_ad % tau_layer(1,ist,i)                                     - &
       & zdown_ad(1,ist,i) *&
       & auxrad_stream%down(ist,1,i) / transmission % tau_layer(1,ist,i) 
      zdown_ad(1,ist,i)  = 0._JPRB
      rad_layer_ad(1,i) = rad_layer_ad(1,i) + zup_ad(1,ist,i)         * &
       & ( 1.0_JPRB-transmission % tau_layer(1,ist,i) ) 
      transmission_ad % tau_layer(1,ist,i) =                                         &
       & transmission_ad % tau_layer(1,ist,i)                                     - &
       & zup_ad(1,ist,i) *auxrad%layer(1,i) 
      zup_ad(1,ist,i)    = 0._JPRB

    Endif  !-------------------------------------------------------------------------------
  enddo
enddo

ist=0
!cdir nodep
Do i=1,nchannels
  prof=lprofiles(i)
  chan=channels(i)
  If(.not. rt8_mode)Then !-------------New code----------------------------------------------

    !---Scattering of the solar beam--------------------------------------------------
    if(addaerosl.or.addclouds)then
      if(profiles(prof)%addsolar)then
        fac1_1_ad = 0.0_jprb
        fac2_1_ad = 0.0_jprb
        fac3_1_ad = 0.0_jprb
        fac4_1_ad = 0.0_jprb
        fac5_1_ad = 0.0_jprb
        fac6_1_ad = 0.0_jprb
        fac7_1_ad = 0.0_jprb

        if(coef%ss_val_chn(chan)==1)then

          !-------------Downward single scattering of the solar beam--------------------------------

          if(raytracing%pathsat(1,prof)/=raytracing%pathsun(1,prof))then

            if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
              zdown_ad(1,ist,i)=0._jprb
            endif

            transmission_ad %tau_layer(1,ist,i)                              = &
             & transmission_ad %tau_layer(1,ist,i)                            - &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC6_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC7_1(IST,i)                                    * &
             & (auxrad_stream%fac5_1(ist,i)                                   - &
             & auxrad_stream%fac4_1(ist,i))                                   / &
             & transmission %tau_layer(1,ist,i)**2 

            fac4_1_ad                                   = &
             & fac4_1_ad                                 - &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC6_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC7_1(IST,i)                                    / &
             & transmission %tau_layer(1,ist,i) 

            fac5_1_ad                                   = &
             & fac5_1_ad                                 + &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC6_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC7_1(IST,i)                                    / &
             & transmission %tau_layer(1,ist,i) 

            fac7_1_ad                                    = &
             & fac7_1_ad                                  + &
             & zdown_ad(1,ist,i)                                  * &
             & auxrad_stream%FAC6_1(IST,i)                                     * &
             & auxrad_stream%FAC2_1(IST,i)                                     * &
             & (auxrad_stream%fac5_1(ist,i)                                    - &
             & auxrad_stream%fac4_1(ist,i))                                    / &
             & transmission %tau_layer(1,ist,i) 

            fac2_1_ad                                    = &
             & fac2_1_ad                                  + &
             & zdown_ad(1,ist,i)                                  * &
             & auxrad_stream%FAC6_1(IST,i)                                     * &
             & auxrad_stream%FAC7_1(IST,i)                                     * &
             & (auxrad_stream%fac5_1(ist,i)                                    - &
             & auxrad_stream%fac4_1(ist,i))                                    / &
             & transmission %tau_layer(1,ist,i) 

            fac6_1_ad                                    = &
             & fac6_1_ad                                  + &
             & zdown_ad(1,ist,i)                                  * &
             & auxrad_stream%FAC2_1(IST,i)                                     * &
             & auxrad_stream%FAC7_1(IST,i)                                     * &
             & (auxrad_stream%fac5_1(ist,i)                                    - &
             & auxrad_stream%fac4_1(ist,i))                                    / &
             & transmission %tau_layer(1,ist,i) 

            raytracing_ad%pathsat(1,prof)=raytracing_ad%pathsat(1,prof)           + &
             & fac7_1_ad*raytracing%pathsun(1,prof)      / &
             & (raytracing%pathsun(1,prof)-raytracing%pathsat(1,prof))**2 

            raytracing_ad%pathsun(1,prof)=raytracing_ad%pathsun(1,prof)           - &
             & fac7_1_ad*raytracing%pathsat(1,prof)      / &
             & (raytracing%pathsun(1,prof)-raytracing%pathsat(1,prof))**2  

          else

            if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
              zdown_ad(1,ist,i)=0._jprb
            endif

            transmission_ad %tau_layer(1,ist,i)=                               &
             & transmission_ad %tau_layer(1,ist,i)                            - &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC6_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC4_1(IST,i)                                    * &
             & transmission % odsun_singlelayer(1,ist,i)                      / &
             & transmission %tau_layer(1,ist,i)**2 

            transmission_ad % odsun_singlelayer(1,ist,i)                     = &
             & transmission_ad % odsun_singlelayer(1,ist,i)                   + &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC6_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC4_1(IST,i)                                    / &
             & transmission %tau_layer(1,ist,i) 

            fac4_1_ad=                                    &
             & fac4_1_ad                                 + &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC6_1(IST,i)                                    * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & transmission % odsun_singlelayer(1,ist,i)                      / &
             & transmission %tau_layer(1,ist,i) 

            fac2_1_ad=                                    &
             & fac2_1_ad                                 + &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC6_1(IST,i)                                    * &
             & auxrad_stream%FAC4_1(IST,i)                                    * &
             & transmission % odsun_singlelayer(1,ist,i)                      / &
             & transmission %tau_layer(1,ist,i) 

            fac6_1_ad=                                    &
             & fac6_1_ad                                 + &
             & zdown_ad(1,ist,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                    * &
             & auxrad_stream%FAC4_1(IST,i)                                    * &
             & transmission % odsun_singlelayer(1,ist,i)                      / &
             & transmission %tau_layer(1,ist,i)  

          endif

          !-------------Upward single scattering of the solar beam----------------------------------

          fac1_1_ad=fac1_1_ad+ &
           & zup_ad(1,ist,i)                                   * &
           & auxrad_stream%FAC2_1(IST,i)                                    * &
           & auxrad_stream%FAC3_1(IST,i)                                    * &
           & (1-transmission % tausun_layer(1,ist,i)) 

          fac2_1_ad=fac2_1_ad+ &
           & zup_ad(1,ist,i)                                   * &
           & auxrad_stream%FAC1_1(IST,i)                                    * &
           & auxrad_stream%FAC3_1(IST,i)                                    * &
           & (1-transmission % tausun_layer(1,ist,i)) 

          fac3_1_ad=fac3_1_ad+ &
           & zup_ad(1,ist,i)                                   * &
           & auxrad_stream%FAC1_1(IST,i)                                    * &
           & auxrad_stream%FAC2_1(IST,i)                                    * &
           & (1-transmission % tausun_layer(1,ist,i)) 

          transmission_ad % tausun_layer(1,ist,i)=                             &
           & transmission_ad % tausun_layer(1,ist,i)                        - &
           & zup_ad(1,ist,i)                                   * &
           & auxrad_stream%FAC1_1(IST,i)                                    * &
           & auxrad_stream%FAC2_1(IST,i)                                    * &
           & auxrad_stream%FAC3_1(IST,i) 

          transmission_scatt_ir_stream_ad%azphacdo(ist,i,1)=                   &
           & transmission_scatt_ir_stream_ad%azphacdo(ist,i,1)              + &
           & fac6_1_ad                                 * &
           & coef % ss_solar_spectrum(chan)*z4pi_r

          transmission_ad % od_singlelayer(1,ist,i)=                           &
           & transmission_ad % od_singlelayer(1,ist,i)                      - &
           & fac5_1_ad                                 * &
           & exp(-transmission % od_singlelayer(1,ist,i)) 

          transmission_ad % odsun_singlelayer(1,ist,i)=                        &
           & transmission_ad % odsun_singlelayer(1,ist,i)                   - &
           & fac4_1_ad                                 * &
           & EXP(-transmission % odsun_singlelayer(1,ist,i)) 

          raytracing_ad%pathsat(1,prof)=raytracing_ad%pathsat(1,prof)            + &
           & fac3_1_ad*raytracing%pathsun(1,prof)     / &
           & (raytracing%pathsun(1,prof)+raytracing%pathsat(1,prof))**2 

          raytracing_ad%pathsun(1,prof)=raytracing_ad%pathsun(1,prof)            - &
           & fac3_1_ad*raytracing%pathsat(1,prof)     / &
           & (raytracing%pathsun(1,prof)+raytracing%pathsat(1,prof))**2 

          transmission_scatt_ir_stream_ad%ssa(ist,i,1)=                        &
           & transmission_scatt_ir_stream_ad%ssa(ist,i,1)                   + &
           & fac2_1_ad 

          transmission_scatt_ir_stream_ad%azphacup(ist,i,1)                  = &
           & transmission_scatt_ir_stream_ad%azphacup(ist,i,1)               + &
           & fac1_1_ad                                  * &
           & coef % ss_solar_spectrum(chan)*z4pi_r

        endif
      endif
    endif

    if(transmission %od_singlelayer(1,ist,i)<min_od.OR.                            &
     & ((1-transmission % tau_layer(1,ist,i))<min_od))then 
      zup_ad(1,ist,i)   =0._JPRB
      zdown_ad(1,ist,i) =0._JPRB
    else
      B1_1 = auxrad%layer(1,i)                   * &
       & (1.-transmission % tau_layer(1,ist,i)) 
      B2_1 = 0.
      B3_1 = 0.
      transmission_ad % tau_layer(1,ist,i)=                                        &
       & transmission_ad % tau_layer(1,ist,i)                           - &
       & zdown_ad(1,ist,i)                                 * &
       & (B1_1+B2_1-B3_1)                                / &
       !                 & (B1_1)                                          / &
       & transmission % tau_layer(1,ist,i)**2 
      B3_AD=-zdown_ad(1,ist,i)                                 / &
       & transmission % tau_layer(1,ist,i) 
      B2_AD=zdown_ad(1,ist,i)                                 / &
       & transmission % tau_layer(1,ist,i) 
      B1_AD=zdown_ad(1,ist,i)                                 / &
       & transmission % tau_layer(1,ist,i) 
      B1_AD=B1_AD+zup_ad(1,ist,i)
      B2_AD=B2_AD-zup_ad(1,ist,i)
      B3_AD=B3_AD+zup_ad(1,ist,i)

      !     B3_ad=0._JPRB
      !     B2_ad=0._JPRB

      rad_layer_ad(1,i)=rad_layer_ad(1,i)+B1_AD                                        * &
       & (1.-transmission % tau_layer(1,ist,i)) 

      transmission_ad % tau_layer(1,ist,i)=                                        &
       & transmission_ad % tau_layer(1,ist,i)                     - &
       & B1_AD*auxrad%layer(1,i) 
      !     B1_AD=0._JPRB
      !      zup_ad(1,ist,i)   =0._JPRB
      !      zdown_ad(1,ist,i) =0._JPRB   
    endif

  Else  !------------Old Code------------------------------------------------------------

    zup_ad(1,ist,i)    = zup_ad(1,ist,i)         + &
     & zdown_ad(1,ist,i)                                          / &
     & transmission % tau_layer(1,ist,i) 
    transmission_ad % tau_layer(1,ist,i) =                                         &
     & transmission_ad % tau_layer(1,ist,i)                                     - &
     & zdown_ad(1,ist,i) *&
     & auxrad_stream%down(ist,1,i) / transmission % tau_layer(1,ist,i) 
    zdown_ad(1,ist,i)  = 0._JPRB
    rad_layer_ad(1,i) = rad_layer_ad(1,i) + zup_ad(1,ist,i)         * &
     & ( 1.0_JPRB-transmission % tau_layer(1,ist,i) ) 
    transmission_ad % tau_layer(1,ist,i) =                                         &
     & transmission_ad % tau_layer(1,ist,i)                                     - &
     & zup_ad(1,ist,i) *auxrad%layer(1,i) 
    zup_ad(1,ist,i)    = 0._JPRB

  Endif  !-------------------------------------------------------------------------------
enddo

rad_ad%clear(:)=0._jprb
rad_ad%cloudy(:)=0._jprb
auxrad_stream_ad%cloudy=0._jprb

!
Call rttov_calcrad_ad( &
 & nchannels,        &! in
 & nprofiles,        &! in
 & channels,         &! in
 & lprofiles,        &! in
 & profiles,         &! in
 & profiles_ad,      &! inout
 & coef,             &! in
 & auxrad%skin,      &! in
 & auxrad%surfair,   &! in
 & auxrad%layer,     &! in
 & rad_skin_ad,      &! in
 & rad_surfair_ad,   &! in
 & rad_layer_ad    )  ! in 
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_AD',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_integrate_ad

