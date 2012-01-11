!OPTION! -pvctl noifopt
Subroutine rttov_integrate_tl( &
 & addcosmic,     &! in
 & addaerosl,     &
 & addclouds,     &
 & nchannels,     &! in
 & nprofiles,     &! in
 & nstreams ,     &! in
 & angles,        &! in
 & channels,      &! in
 & lprofiles,     &! in
 & emissivity,    &! in
 & emissivity_tl,    &! in
 & reflectivity,     &! in
 & reflectivity_tl,  &! in
 & fresnrefl,        &! in
 & fresnrefl_tl,     &! in
 & sunglint,         &! in
 & sunglint_tl,      &! in
 & transmission,     &! in
 & transmission_tl,  &! in
 & transmission_scatt_ir_stream,&
 & transmission_scatt_ir_stream_tl,&
 & profiles,         &! in
 & profiles_tl,      &! in
 & aux_prof,         &! in
 & aux_prof_tl,      &! in
 & coef,             &! in
 & raytracing,       &! in
 & raytracing_tl,    &! in
 & ircld,            &! in
 & ircld_tl,         &! in
 & rad ,             &! in
 & auxrad ,          &! in
 & auxrad_stream,    &! in
 & auxrad_stream_tl, &! in
 & rad_tl           ) ! inout  
!
! Description:
! To perform TL of integration of radiative transfer equation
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
! ECMWF Research Dept. Tech. Memo. 425 (available from the librarian at ECMWF)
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
!  1.4     28/02/2005   Improved vectorisation (D Dent)
!  1.5     29/03/2005   Add end of header comment (J. Cameron)
!  1.6     01/06/2005   Marco Matricardi (ECMWF):
!             --        IASI capability added.
!             --        Linear in tau approximation for RT equation introduced.
!             --        Solar radiation introduced for IASI and AIRS.
!  1.7     03/01/2007   Corrected bugs in'old code' R Saunders
!  1.8     08/02/2007   Removed polarisation index (R Saunders)
!  1.9     11/03/2007   Reintroduced overcast radiance (R Saunders)
!  1.10    15/11/2007   Changed skin to surfair for overcast radiances(RSaunders) 
!  1.11    27/11/2007   Optimised for NEC/IBM (D Salmond)
!  1.12    21/12/2007   Added polarimetric option (R. Saunders)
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
 & sensor_id_po   ,   &
 & surftype_land  ,   &
 & surftype_sea   ,   &
 & deg2rad        ,   &
 & pi             ,   &
 & rt8_mode       ,   &
 & min_tau        ,   &
 & min_od

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

Use rttov_types, Only :             &
 & geometry_Type              , &
 & rttov_coef                 , &
 & profile_Type               , &
 & profile_aux                , &
 & transmission_Type          , &
 & transmission_scatt_ir_type , &
 & sunglint_type              , &
 & radiance_Type              , &
 & ircld_type                 , &
 & raytracing_type            , &
 & radiance_aux  


Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
Implicit None


!subroutine arguments:
Logical,             Intent(in)    :: addcosmic
Logical,             Intent(in)    :: addaerosl
Logical,             Intent(in)    :: addclouds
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
Type(profile_Type),  Intent(in)  ,Target    :: profiles                    (nprofiles)
Type(profile_aux) ,  Intent(in)  ,Target    :: aux_prof                    (nprofiles)
Type(transmission_Type)          ,Intent(in):: transmission                
type(transmission_scatt_ir_type) ,intent(in):: transmission_scatt_ir_stream
Type(ircld_type)                 ,intent(in):: ircld
Type(raytracing_type)            ,intent(in):: raytracing
Type(sunglint_Type)              ,Intent(in):: sunglint                    (nprofiles)
Type(radiance_Type), Intent(in)    :: rad
Type(radiance_aux),  Intent(inout) :: auxrad
Type(radiance_aux),  Intent(inout) :: auxrad_stream

Real(Kind=jprb),                Intent(in)    :: emissivity_tl(nchannels)
Real(Kind=jprb),                Intent(in)    :: reflectivity_tl(nchannels)
Real(Kind=jprb),                Intent(in)    :: fresnrefl_tl(nchannels)
Type(profile_Type),  Intent(in) ,Target   :: profiles_tl(nprofiles)
Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof_tl(nprofiles)
Type(transmission_Type)          ,Intent(in)      :: transmission_tl               
type(transmission_scatt_ir_type) ,intent(in)      :: transmission_scatt_ir_stream_tl
Type(ircld_type)                 ,intent(in)      :: ircld_tl
Type(raytracing_type)            ,intent(in)      :: raytracing_tl
Type(radiance_Type)              ,Intent(inout)   :: rad_tl ! in because of mem allocation
Type(sunglint_Type)              ,Intent(in)      :: sunglint_tl                    (nprofiles)
Type(radiance_aux),  Intent(inout) :: auxrad_stream_tl

!INTF


#include "rttov_calcbt_tl.h"
#include "rttov_calcrad_tl.h"


!local variables:
Real(Kind=jprb) :: rad_tmp,dtau_lay,daux_lay,dtau_lay_tl,daux_lay_tl
Real(Kind=jprb) :: tau_layer_r_tl,tau_layer_rm1_tl,od_singlelayer_r_tl
Real(Kind=jprb) :: meanrad_up
Real(Kind=jprb) :: meanrad_down
Real(Kind=jprb) :: meanrad_down_ref
Real(Kind=jprb) :: rad_tmp_tl
Real(Kind=jprb) :: rad_up_tl(profiles(1) % nlevels,0:nstreams)
Real(Kind=jprb) :: rad_dwn_tl(profiles(1) % nlevels,0:nstreams)
Real(Kind=jprb) :: rad_up_tl_chan(nchannels,profiles(1) % nlevels,0:nstreams)
Real(Kind=jprb) :: rad_dwn_tl_chan(nchannels,profiles(1) % nlevels,0:nstreams)
Real(Kind=jprb) :: zup_tl(profiles(1) % nlevels,0:nstreams,nchannels)
Real(Kind=jprb) :: zdown_tl(profiles(1) % nlevels,0:nstreams,nchannels)
Real(Kind=jprb) :: meanrad_up_tl
Real(Kind=jprb) :: meanrad_down_tl
Real(Kind=jprb) :: tau_prod,z4pi_r,pi_r

Real(Kind=jprb) :: cfraction(nchannels)
Real(Kind=jprb) :: cfraction_tl(nchannels)

! rad_down_cloud overwrite auxrad % down_cloud
! because it is in input/output of several code lines
Real(Kind=jprb) :: rad_down_cloud(profiles(1) % nlevels, nchannels)
Real(Kind=jprb) :: rad_layer_tl(profiles(1) % nlevels, nchannels)
Real(Kind=jprb) :: rad_surfair_tl(nchannels)
Real(Kind=jprb) :: rad_skin_tl(nchannels)
Real(Kind=jprb) :: rad_down_tl(profiles(1) % nlevels, nchannels)
Real(Kind=jprb) :: rad_down_cloud_tl(profiles(1) % nlevels, nchannels)
Real(Kind=jprb) :: b1_1,b2_1,b3_1
Real(Kind=jprb) :: b1_2,b2_2,b3_2
Real(Kind=jprb) :: b1_3,b2_3,b3_3
Real(Kind=jprb) :: b1_tl
Real(Kind=jprb) :: b2_tl
Real(Kind=jprb) :: b3_tl
Real(Kind=jprb) :: fac1_1_tl
Real(Kind=jprb) :: fac2_1_tl
Real(Kind=jprb) :: fac3_1_tl
Real(Kind=jprb) :: fac4_1_tl
Real(Kind=jprb) :: fac5_1_tl
Real(Kind=jprb) :: fac6_1_tl
Real(Kind=jprb) :: fac7_1_tl
Real(Kind=jprb) :: fac1_2_tl
Real(Kind=jprb) :: fac2_2_tl
Real(Kind=jprb) :: fac3_2_tl
Real(Kind=jprb) :: fac4_2_tl
Real(Kind=jprb) :: fac5_2_tl
Real(Kind=jprb) :: fac6_2_tl
Real(Kind=jprb) :: fac7_2_tl
Real(Kind=jprb) :: fac1_3_tl
Real(Kind=jprb) :: fac2_3_tl
Real(Kind=jprb) :: fac3_3_tl
Real(Kind=jprb) :: fac4_3_tl
Real(Kind=jprb) :: fac5_3_tl
Real(Kind=jprb) :: fac6_3_tl
Real(Kind=jprb) :: fac7_3_tl

Integer(Kind=jpim) :: i,j,lev,lev1,prof,chan,ist
Integer(Kind=jpim) :: pol_id       ! polarisation indice

! Type(profile_aux),   Pointer   :: aux
! Type(profile_aux),   Pointer   :: aux_tl

real(Kind=jprb)    :: v1(nchannels,profiles(1)%nlevels,2), v2(nchannels), p1, p2
real(Kind=jprb)    :: pfraction(nchannels)
real(Kind=jprb)    :: tau_layer_r, tau_layer_rm1, od_singlelayer_r

integer(Kind=jpim) :: iv1(nchannels), iv2(nchannels), iv3(nchannels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header --------------------------------------------------------
!-------------------------------------------------------------------------------
! initialise radiance structure cloud flag
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_TL',0_jpim,ZHOOK_HANDLE)
! rad_tl % lcloud = addcloud
z4pi_r = 1.0_JPRB/(4._jprb*pi)
pi_r = 1.0_JPRB/pi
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
!-------------------------------------
Do i = 1, nchannels
  j   = lprofiles(i)
  !    aux     => aux_prof( j )
  !    aux_tl  => aux_prof_tl( j )
  cfraction(i)       = aux_prof( j )%cfraction
  cfraction_tl(i)    = aux_prof_tl( j )%cfraction
  pfraction(i)       = aux_prof( j )%pfraction_surf
  iv2(i)             = aux_prof( j )%nearestlev_surf
  iv3(i) = iv2(i) - 1
  If ( pfraction(i) < 0.0_JPRB ) iv3(i) = iv3(i) + 1
End Do

!2.1 layer above top pressure level
!----------------------------------
!
ist=0
!cdir nodep
Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)


  !---Thermal radiation: new code-----------------------------------------------------------

  If (.not. rt8_mode)Then
    if(transmission %od_singlelayer(1,ist,i)<min_od.OR.                        &
     & ((1-transmission % tau_layer(1,ist,i))<min_od))then 

      zup_tl(1,ist,i)   =0._JPRB
      zdown_tl(1,ist,i) =0._JPRB

    else
      tau_layer_r=1.0_JPRB/transmission % tau_layer(1,ist,i)
      B1_1 = auxrad%layer(1,i)                   * &
       & (1.-transmission % tau_layer(1,ist,i)) 
      B2_1 = 0.
      B3_1 = 0.

      B1_TL = rad_layer_tl(1,i)*(1.-transmission % tau_layer(1,ist,i))       - &
       & transmission_tl % tau_layer(1,ist,i)*auxrad%layer(1,i) 

      B2_TL = 0._JPRB

      B3_TL = 0._JPRB

      zup_tl(1,ist,i)   =(B1_TL-B2_TL+B3_TL)

      tau_layer_r_tl = -transmission_tl % tau_layer(1,ist,i) * &
       & tau_layer_r**2

      zdown_tl(1,ist,i) =(B1_TL+B2_TL-B3_TL)                      * &
       & tau_layer_r                                 + &
       & tau_layer_r_tl                           * &
       & (B1_1+B2_1-B3_1)
    endif

    !---Scattering of the solar beam--------------------------------------------------

    if(addaerosl.or.addclouds)then
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then

          !-------------Upward single scattering of the solar beam----------------------------------

          fac1_1_tl=coef % ss_solar_spectrum(chan)    * &
           & transmission_scatt_ir_stream_tl%azphacup(ist,i,1)*z4pi_r

          fac2_1_tl=                                    &
           & transmission_scatt_ir_stream_tl%ssa(ist,i,1) 

          fac3_1_tl=(raytracing_tl%pathsat(1,prof)   * &
           & raytracing%pathsun(1,prof)                                      - &
           & raytracing%pathsat(1,prof)*raytracing_tl%pathsun(1,prof))      / &
           & (raytracing%pathsun(1,prof)+raytracing%pathsat(1,prof))**2 

          fac4_1_tl=                                    &
           & -transmission_tl % odsun_singlelayer(1,ist,i)              * &
           & EXP(-transmission % odsun_singlelayer(1,ist,i)) 

          fac5_1_tl=                                    &
           & -transmission_tl % od_singlelayer(1,ist,i)                 * &
           & exp(-transmission % od_singlelayer(1,ist,i)) 


          fac6_1_tl=coef % ss_solar_spectrum(chan)    * &
           & transmission_scatt_ir_stream_tl%azphacdo(ist,i,1)*z4pi_r

          zup_tl(1,ist,i)=zup_tl(1,ist,i)  + &
           & fac1_1_tl                             * &
           & auxrad_stream%FAC2_1(IST,i)                                * &
           & auxrad_stream%FAC3_1(IST,i)                                * &
           & (1-transmission % tausun_layer(1,ist,i))                   + &
           & fac2_1_tl                             * &
           & auxrad_stream%FAC1_1(IST,i)                                * &
           & auxrad_stream%FAC3_1(IST,i)                                *                     &
           & (1-transmission % tausun_layer(1,ist,i))                   + &
           & fac3_1_tl                             * &
           & auxrad_stream%FAC1_1(IST,i)                                * &
           & auxrad_stream%FAC2_1(IST,i)                                * &
           & (1-transmission % tausun_layer(1,ist,i))                   - &
           & transmission_tl % tausun_layer(1,ist,i)                    * &
           & auxrad_stream%FAC1_1(IST,i)                                * &
           & auxrad_stream%FAC2_1(IST,i)                                * &
           & auxrad_stream%FAC3_1(IST,i) 


          !-------------Downward single scattering of the solar beam--------------------------------

          if(raytracing%pathsat(1,prof)/=raytracing%pathsun(1,prof))then

            fac7_1_tl=                                    &
             & (raytracing%pathsun(1,prof)*raytracing_tl%pathsat(1,prof)       - &
             & raytracing_tl%pathsun(1,prof)*raytracing%pathsat(1,prof))      / &
             & (raytracing%pathsun(1,prof)-raytracing%pathsat(1,prof))**2 

            zdown_tl(1,ist,i)=                                    &
             & zdown_tl(1,ist,i)                                + &
             & fac6_1_tl                                * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & auxrad_stream%FAC7_1(IST,i)                                 * &
             & (auxrad_stream%fac5_1(ist,i)                                - &
             & auxrad_stream%fac4_1(ist,i))                                / &
             & transmission %tau_layer(1,ist,i)                            + &
             &fac2_1_tl                                * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC7_1(IST,i)                                 * &
             & (auxrad_stream%fac5_1(ist,i)                                - &
             & auxrad_stream%fac4_1(ist,i))                                / &
             & transmission %tau_layer(1,ist,i)                            + &
             & fac7_1_tl                                * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & (auxrad_stream%fac5_1(ist,i)                                - &
             & auxrad_stream%fac4_1(ist,i))                                / &
             & transmission %tau_layer(1,ist,i)                            + &
             & fac5_1_tl                                * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & auxrad_stream%FAC7_1(IST,i)                                 / &
             & transmission %tau_layer(1,ist,i)                            - &
             & fac4_1_tl                                * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & auxrad_stream%FAC7_1(IST,i)                                 / &
             & transmission %tau_layer(1,ist,i)                            - &
             & transmission_tl %tau_layer(1,ist,i)                           * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & auxrad_stream%FAC7_1(IST,i)                                 * &
             & (auxrad_stream%fac5_1(ist,i)                                - &
             & auxrad_stream%fac4_1(ist,i))                                / &
             & transmission %tau_layer(1,ist,i)**2  

            if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
              zdown_tl(1,ist,i)=0._jprb
            endif
          else

            zdown_tl(1,ist,i)=                                    &
             & zdown_tl(1,ist,i)                                + &
             & fac6_1_tl                                * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & auxrad_stream%FAC4_1(IST,i)                                 * &
             & transmission % odsun_singlelayer(1,ist,i)                   / &
             & transmission %tau_layer(1,ist,i)                            + &
             &fac2_1_tl                                * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC4_1(IST,i)                                 * &
             & transmission % odsun_singlelayer(1,ist,i)                   / &
             & transmission %tau_layer(1,ist,i)                            + &
             & fac4_1_tl                                * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & transmission % odsun_singlelayer(1,ist,i)                   / &
             & transmission %tau_layer(1,ist,i)                            + &
             & transmission_tl % odsun_singlelayer(1,ist,i)                  * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & auxrad_stream%FAC4_1(IST,i)                                 / &
             & transmission %tau_layer(1,ist,i)                            - &
             & transmission_tl %tau_layer(1,ist,i)                           * &
             & auxrad_stream%FAC6_1(IST,i)                                 * &
             & auxrad_stream%FAC2_1(IST,i)                                 * &
             & auxrad_stream%FAC4_1(IST,i)                                 * &
             & transmission % odsun_singlelayer(1,ist,i)                   / &
             & transmission %tau_layer(1,ist,i)**2 

            if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
              zdown_tl(1,ist,i)=0._jprb
            endif

          endif

        endif
      endif
    endif

    !-------Thermal radiation:old code--------------------------------------------------------

  else

    zup_tl(1,ist,i)   = rad_layer_tl(1,i)                       * &
     & ( 1.0_JPRB-transmission % tau_layer(1,ist,i) )            - &
     & auxrad%layer(1,i) * transmission_tl % tau_layer(1,ist,i)   
    zdown_tl(1,ist,i) = (zup_tl(1,ist,i)     - &
     & auxrad_stream%down(ist,1,i)                               * &
     & transmission_tl % tau_layer(1,ist,i))                     / &
     & transmission % tau_layer(1,ist,i)  
  Endif
Enddo
Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)

  do ist=1,ircld%nstream(prof)

    !---Thermal radiation: new code-----------------------------------------------------------

    If (.not. rt8_mode)Then
      if(transmission %od_singlelayer(1,ist,i)<min_od.OR.                        &
       & ((1-transmission % tau_layer(1,ist,i))<min_od))then 

        zup_tl(1,ist,i)   =0._JPRB
        zdown_tl(1,ist,i) =0._JPRB

      else
        tau_layer_r=1.0_JPRB/transmission % tau_layer(1,ist,i)
        B1_1 = auxrad%layer(1,i)                   * &
         & (1.-transmission % tau_layer(1,ist,i)) 
        B2_1 = 0.
        B3_1 = 0.

        B1_TL = rad_layer_tl(1,i)*(1.-transmission % tau_layer(1,ist,i))       - &
         & transmission_tl % tau_layer(1,ist,i)*auxrad%layer(1,i) 

        B2_TL = 0._JPRB

        B3_TL = 0._JPRB

        zup_tl(1,ist,i)   =(B1_TL-B2_TL+B3_TL)

        tau_layer_r_tl = -transmission_tl % tau_layer(1,ist,i) * &
         & tau_layer_r**2

        zdown_tl(1,ist,i) =(B1_TL+B2_TL-B3_TL)                      * &
         & tau_layer_r                                 + &
         & tau_layer_r_tl                           * &
         & (B1_1+B2_1-B3_1)
      endif

      !---Scattering of the solar beam--------------------------------------------------

      if(addaerosl.or.addclouds)then
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then

            !-------------Upward single scattering of the solar beam----------------------------------

            fac1_1_tl=coef % ss_solar_spectrum(chan)    * &
             & transmission_scatt_ir_stream_tl%azphacup(ist,i,1)*z4pi_r

            fac2_1_tl=                                    &
             & transmission_scatt_ir_stream_tl%ssa(ist,i,1) 

            fac3_1_tl=(raytracing_tl%pathsat(1,prof)   * &
             & raytracing%pathsun(1,prof)                                      - &
             & raytracing%pathsat(1,prof)*raytracing_tl%pathsun(1,prof))      / &
             & (raytracing%pathsun(1,prof)+raytracing%pathsat(1,prof))**2 

            fac4_1_tl=                                    &
             & -transmission_tl % odsun_singlelayer(1,ist,i)              * &
             & EXP(-transmission % odsun_singlelayer(1,ist,i)) 

            fac5_1_tl=                                    &
             & -transmission_tl % od_singlelayer(1,ist,i)                 * &
             & exp(-transmission % od_singlelayer(1,ist,i)) 


            fac6_1_tl=coef % ss_solar_spectrum(chan)    * &
             & transmission_scatt_ir_stream_tl%azphacdo(ist,i,1)*z4pi_r

            zup_tl(1,ist,i)=zup_tl(1,ist,i)  + &
             & fac1_1_tl                             * &
             & auxrad_stream%FAC2_1(IST,i)                                * &
             & auxrad_stream%FAC3_1(IST,i)                                * &
             & (1-transmission % tausun_layer(1,ist,i))                   + &
             & fac2_1_tl                             * &
             & auxrad_stream%FAC1_1(IST,i)                                * &
             & auxrad_stream%FAC3_1(IST,i)                                *                     &
             & (1-transmission % tausun_layer(1,ist,i))                   + &
             & fac3_1_tl                             * &
             & auxrad_stream%FAC1_1(IST,i)                                * &
             & auxrad_stream%FAC2_1(IST,i)                                * &
             & (1-transmission % tausun_layer(1,ist,i))                   - &
             & transmission_tl % tausun_layer(1,ist,i)                    * &
             & auxrad_stream%FAC1_1(IST,i)                                * &
             & auxrad_stream%FAC2_1(IST,i)                                * &
             & auxrad_stream%FAC3_1(IST,i) 


            !-------------Downward single scattering of the solar beam--------------------------------

            if(raytracing%pathsat(1,prof)/=raytracing%pathsun(1,prof))then

              fac7_1_tl=                                    &
               & (raytracing%pathsun(1,prof)*raytracing_tl%pathsat(1,prof)       - &
               & raytracing_tl%pathsun(1,prof)*raytracing%pathsat(1,prof))      / &
               & (raytracing%pathsun(1,prof)-raytracing%pathsat(1,prof))**2 

              zdown_tl(1,ist,i)=                                    &
               & zdown_tl(1,ist,i)                                + &
               & fac6_1_tl                                * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & auxrad_stream%FAC7_1(IST,i)                                 * &
               & (auxrad_stream%fac5_1(ist,i)                                - &
               & auxrad_stream%fac4_1(ist,i))                                / &
               & transmission %tau_layer(1,ist,i)                            + &
               &fac2_1_tl                                * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC7_1(IST,i)                                 * &
               & (auxrad_stream%fac5_1(ist,i)                                - &
               & auxrad_stream%fac4_1(ist,i))                                / &
               & transmission %tau_layer(1,ist,i)                            + &
               & fac7_1_tl                                * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & (auxrad_stream%fac5_1(ist,i)                                - &
               & auxrad_stream%fac4_1(ist,i))                                / &
               & transmission %tau_layer(1,ist,i)                            + &
               & fac5_1_tl                                * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & auxrad_stream%FAC7_1(IST,i)                                 / &
               & transmission %tau_layer(1,ist,i)                            - &
               & fac4_1_tl                                * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & auxrad_stream%FAC7_1(IST,i)                                 / &
               & transmission %tau_layer(1,ist,i)                            - &
               & transmission_tl %tau_layer(1,ist,i)                           * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & auxrad_stream%FAC7_1(IST,i)                                 * &
               & (auxrad_stream%fac5_1(ist,i)                                - &
               & auxrad_stream%fac4_1(ist,i))                                / &
               & transmission %tau_layer(1,ist,i)**2  

              if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
                zdown_tl(1,ist,i)=0._jprb
              endif
            else

              zdown_tl(1,ist,i)=                                    &
               & zdown_tl(1,ist,i)                                + &
               & fac6_1_tl                                * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & auxrad_stream%FAC4_1(IST,i)                                 * &
               & transmission % odsun_singlelayer(1,ist,i)                   / &
               & transmission %tau_layer(1,ist,i)                            + &
               &fac2_1_tl                                * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC4_1(IST,i)                                 * &
               & transmission % odsun_singlelayer(1,ist,i)                   / &
               & transmission %tau_layer(1,ist,i)                            + &
               & fac4_1_tl                                * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & transmission % odsun_singlelayer(1,ist,i)                   / &
               & transmission %tau_layer(1,ist,i)                            + &
               & transmission_tl % odsun_singlelayer(1,ist,i)                  * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & auxrad_stream%FAC4_1(IST,i)                                 / &
               & transmission %tau_layer(1,ist,i)                            - &
               & transmission_tl %tau_layer(1,ist,i)                           * &
               & auxrad_stream%FAC6_1(IST,i)                                 * &
               & auxrad_stream%FAC2_1(IST,i)                                 * &
               & auxrad_stream%FAC4_1(IST,i)                                 * &
               & transmission % odsun_singlelayer(1,ist,i)                   / &
               & transmission %tau_layer(1,ist,i)**2 

              if(auxrad_stream%down_ref(ist,1,i)<0._jprb)then
                zdown_tl(1,ist,i)=0._jprb
              endif

            endif

          endif
        endif
      endif

      !-------Thermal radiation:old code--------------------------------------------------------

    else

      zup_tl(1,ist,i)   = rad_layer_tl(1,i)                       * &
       & ( 1.0_JPRB-transmission % tau_layer(1,ist,i) )            - &
       & auxrad%layer(1,i) * transmission_tl % tau_layer(1,ist,i)   
      zdown_tl(1,ist,i) = (zup_tl(1,ist,i)     - &
       & auxrad_stream%down(ist,1,i)                               * &
       & transmission_tl % tau_layer(1,ist,i))                     / &
       & transmission % tau_layer(1,ist,i)  
    Endif
  Enddo
Enddo

!---------------------------------------------------------------------------------------
!2.2 layers between standard pressure levels
!---------------------------------------------------------------------------------------

ist=0


#ifdef RTTOV_ARCH_VECTOR
Do lev = 2, profiles(1) % nlevels
!cdir nodep
  Do i = 1, nchannels
    prof=lprofiles(i)
    chan=channels(i)
#else
Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  Do lev = 2, profiles(1) % nlevels
#endif


    if(.not. rt8_mode)then

      !---The optical depth cannot be computed for this layer so that the average---------------
      !   source function is used for the layer

      if(transmission % tau_layer(lev-1,ist,i)>=0.and.                         &
       & transmission % tau_layer(lev,ist,i)<0)then 
        rad_up_tl(lev,ist) = 0.5_JPRB *((( auxrad%layer(lev,i)  + auxrad%layer(lev-1,i))* &
         & ( transmission_tl % tau_layer(lev-1,ist,i)                        - &
         & transmission_tl % tau_layer(lev,ist,i) ))                         + &
         & (( rad_layer_tl(lev,i)   + rad_layer_tl(lev-1,i))                 * &
         & ( transmission % tau_layer(lev-1,ist,i)                           - &
         & transmission % tau_layer(lev,ist,i)    ))) 

        rad_dwn_tl(lev,ist) = 0.0_JPRB
      else
        !-----------------------------------------------------------------------------------------
        if(transmission %od_singlelayer(lev,ist,i)<min_od.OR.                  &
         & (transmission % tau_layer(lev-1,ist,i)                           - &
         & transmission % tau_layer(lev,ist,i))<min_od)THEN 

          rad_up_tl(lev,ist) = 0._JPRB
          rad_dwn_tl(lev,ist) = 0.0_JPRB
        else

          od_singlelayer_r=1.0_JPRB/transmission % od_singlelayer(lev,ist,i)
          dtau_lay = &
           & (transmission % tau_layer(lev-1,ist,i)               - &
           &  transmission % tau_layer(lev  ,ist,i) ) 
          daux_lay = (auxrad%layer(lev,i)-auxrad%layer(lev-1,i))
          dtau_lay_tl = &
           & (transmission_tl % tau_layer(lev-1,ist,i)               - &
           &  transmission_tl % tau_layer(lev  ,ist,i) ) 
          daux_lay_tl = (rad_layer_tl(lev,i)-rad_layer_tl(lev-1,i))
          B1_TL=rad_layer_tl(lev-1,i)*dtau_lay                                 + &
           & auxrad%layer(lev-1,i)*dtau_lay_tl

          B2_TL=daux_lay_tl*transmission % tau_layer(lev,ist,i) + &
           & transmission_tl % tau_layer(lev,ist,i)*daux_lay

          od_singlelayer_r_tl = -transmission_tl % od_singlelayer(lev,ist,i) * &
           & od_singlelayer_r**2

          B3_TL=daux_lay_tl*dtau_lay*od_singlelayer_r + &
           & daux_lay*dtau_lay_tl*od_singlelayer_r    + &
           & daux_lay*dtau_lay*od_singlelayer_r_tl

          rad_up_tl(lev,ist)   = (B1_TL-B2_TL+B3_TL)

          If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
            tau_layer_r=1.0_JPRB/transmission % tau_layer(lev,ist,i)
            tau_layer_rm1=1.0_JPRB/transmission % tau_layer(lev-1,ist,i)
            tau_layer_r_tl = -transmission_tl % tau_layer(lev,ist,i) * &
             & tau_layer_r**2
            tau_layer_rm1_tl = -transmission_tl % tau_layer(lev-1,ist,i) * &
             & tau_layer_rm1**2
            B1_2 = auxrad%layer(lev-1,i)     * &
             & dtau_lay
            B2_2 =                             &
             & daux_lay * &
             & transmission % tau_layer(lev,ist,i) 

            B3_2 =                            &
             & daux_lay     * &
             & dtau_lay     * &
             & od_singlelayer_r
            rad_dwn_tl(lev,ist) =B1_TL*(tau_layer_rm1* &
             & tau_layer_r)                       - &
             & B3_TL*(tau_layer_rm1               * &
             & tau_layer_r)                       + &
             & B2_TL*(tau_layer_r**2)             + &
             & (B1_2-B3_2)                        * &
             & (tau_layer_rm1_tl             * &
             & tau_layer_r                        + &
             & tau_layer_r_tl                * &
             & tau_layer_rm1)                     + &
             & B2_2                               * &
             & tau_layer_r_tl                * &
             & 2._JPRB*tau_layer_r

          else
            rad_dwn_tl(lev,ist) = 0.0_JPRB
          End If

        endif
      endif

      !---Scattering of the solar beam----------------------------------------------------------

      if(addaerosl.OR.addclouds)then
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then

            !----------------Upward single scattering of the solar beam-------------------------------

            fac1_2_tl=                               &
             & coef % ss_solar_spectrum(chan)                                      * &
             & transmission_scatt_ir_stream_tl%azphacup(ist,i,lev)*z4pi_r 


            fac2_2_tl=                               &
             & transmission_scatt_ir_stream_tl%ssa(ist,i,lev) 

            fac3_2_tl=                               &
             & (raytracing_tl%pathsat(lev,prof)*raytracing%pathsun(lev,prof)     - &
             & raytracing%pathsat(lev,prof)*raytracing_tl%pathsun(lev,prof))     / &
             & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

            fac4_2_tl=                               &
             & -transmission_tl % odsun_singlelayer(lev,ist,i)               * &
             & exp(-transmission % odsun_singlelayer(lev,ist,i)) 


            fac5_2_tl=                               &
             & -transmission_tl % od_singlelayer(lev,ist,i)                  * &
             & exp(-transmission % od_singlelayer(lev,ist,i)) 

            fac6_2_tl=                               &
             & coef % ss_solar_spectrum(chan)                                      * &
             & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lev)*z4pi_r 

            rad_up_tl(lev,ist)    =   rad_up_tl(lev,ist)+                     &
             & fac1_2_tl                          *  &
             & auxrad_stream%fac2_2(lev,ist,i)                             * &
             & auxrad_stream%fac3_2(lev,ist,i)                             * &
             & (transmission % tausun_layer(lev-1,ist,i)                   - &
             & transmission % tausun_layer(lev,ist,i))                     + &
             & fac2_2_tl                          * &
             & auxrad_stream%fac1_2(lev,ist,i)                             * &
             & auxrad_stream%fac3_2(lev,ist,i)                             * &
             & (transmission % tausun_layer(lev-1,ist,i)                   - &
             & transmission % tausun_layer(lev,ist,i))                     + &
             & fac3_2_tl                            * &
             & auxrad_stream%fac1_2(lev,ist,i)                             * &
             & auxrad_stream%fac2_2(lev,ist,i)                             * &
             & (transmission % tausun_layer(lev-1,ist,i)                   - &
             & transmission % tausun_layer(lev,ist,i))                     + &
             & (transmission_tl % tausun_layer(lev-1,ist,i)                - &
             & transmission_tl % tausun_layer(lev,ist,i))                  * &
             & auxrad_stream%fac1_2(lev,ist,i)                             * &
             & auxrad_stream%fac2_2(lev,ist,i)                             * &
             & auxrad_stream%fac3_2(lev,ist,i) 

            !-------------------Downward single scattering of the solar beam--------------------------

            if(raytracing%pathsat(lev,prof) /=                                     &
             & raytracing%pathsun(lev,prof))then 

              fac7_2_tl=                             &
               & (raytracing%pathsun(lev,prof)*raytracing_tl%pathsat(lev,prof)   - &
               & raytracing_tl%pathsun(lev,prof)*raytracing%pathsat(lev,prof))  / &
               & (raytracing%pathsun(lev,prof)-raytracing%pathsat(lev,prof))**2 

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              rad_dwn_tl(lev,ist)  = rad_dwn_tl(lev,ist)+                     &
               & fac6_2_tl                          * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac7_2(lev,ist,i)                           * &
               & (auxrad_stream%fac5_2(lev,ist,i)                          - &
               & auxrad_stream%fac4_2(lev,ist,i))                          * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & fac2_2_tl                          * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac7_2(lev,ist,i)                           * &
               & (auxrad_stream%fac5_2(lev,ist,i)                          - &
               & auxrad_stream%fac4_2(lev,ist,i))                          * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & fac7_2_tl                          * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & (auxrad_stream%fac5_2(lev,ist,i)                          - &
               & auxrad_stream%fac4_2(lev,ist,i))                          * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & fac5_2_tl                          * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac7_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       - &
               & fac4_2_tl                          * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac7_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & transmission_tl %tausun_layer(lev-1,ist,i)                  * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac7_2(lev,ist,i)                           * &
               & (auxrad_stream%fac5_2(lev,ist,i)                          - &
               & auxrad_stream%fac4_2(lev,ist,i))                          / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       - &
               & transmission_tl %tau_layer(lev-1,ist,i)                     * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac7_2(lev,ist,i)                           * &
               & (auxrad_stream%fac5_2(lev,ist,i)                          - &
               & auxrad_stream%fac4_2(lev,ist,i))                          * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)**2                  * &
               & transmission %tau_layer(lev,ist,i))                       - &
               & transmission_tl %tau_layer(lev,ist,i)                       * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac7_2(lev,ist,i)                           * &
               & (auxrad_stream%fac5_2(lev,ist,i)                          - &
               & auxrad_stream%fac4_2(lev,ist,i))                          * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i)**2) 
             else
               rad_dwn_tl(lev,ist)=0._jprb
             endif
            else
              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              rad_dwn_tl(lev,ist)  =   rad_dwn_tl(lev,ist)                 + &
               & fac6_2_tl                          * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac4_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   * &
               & transmission % odsun_singlelayer(lev,ist,i)               / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & fac2_2_tl                          * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac4_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   * &
               & transmission % odsun_singlelayer(lev,ist,i)               / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & fac4_2_tl                          * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   * &
               & transmission % odsun_singlelayer(lev,ist,i)               / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & transmission_tl %tausun_layer(lev-1,ist,i)                  * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac4_2(lev,ist,i)                           * &
               & transmission % odsun_singlelayer(lev,ist,i)               / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       + &
               & transmission_tl % odsun_singlelayer(lev,ist,i)              * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac4_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i))                       - &
               & transmission_tl %tau_layer(lev-1,ist,i)                     * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac4_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   * &
               & transmission % odsun_singlelayer(lev,ist,i)               / &
               & (transmission %tau_layer(lev-1,ist,i)**2                  * &
               & transmission %tau_layer(lev,ist,i))                       - &
               & transmission_tl %tau_layer(lev,ist,i)                       * &
               & auxrad_stream%fac6_2(lev,ist,i)                           * &
               & auxrad_stream%fac2_2(lev,ist,i)                           * &
               & auxrad_stream%fac4_2(lev,ist,i)                           * &
               & transmission %tausun_layer(lev-1,ist,i)                   * &
               & transmission % odsun_singlelayer(lev,ist,i)               / &
               & (transmission %tau_layer(lev-1,ist,i)                     * &
               & transmission %tau_layer(lev,ist,i)**2) 
             else
               rad_dwn_tl(lev,ist)=0._jprb
             endif

            endif
          endiF
        endif
      endif

    Else

      !--Old code layer mean--------------------------------------------------------------------

      meanrad_up = 0.5_JPRB * ( auxrad%layer(lev,i)   + auxrad%layer(lev-1,i) )    * &
       & (transmission % tau_layer(lev-1,ist,i)                              - &
       & transmission % tau_layer(lev,ist,i)   ) 

      meanrad_up_tl = 0.5_JPRB *((( auxrad%layer(lev,i)  + auxrad%layer(lev-1,i))  * &
       & ( transmission_tl % tau_layer(lev-1,ist,i)                          - &
       & transmission_tl % tau_layer(lev,ist,i) ))                           + &
       & (( rad_layer_tl(lev,i)   + rad_layer_tl(lev-1,i))                         * &
       & ( transmission % tau_layer(lev-1,ist,i)                             - &
       & transmission % tau_layer(lev,ist,i)    ))) 
      zup_tl(lev,ist,i) = zup_tl(lev-1,ist,i) + meanrad_up_tl             ! RWS

      If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
        tau_prod = transmission % tau_layer(lev,ist,i)                       * &
         & transmission % tau_layer(lev-1,ist,i)          
        v1(i,lev,1) = meanrad_up / tau_prod               !RWS
        v1(i,lev,2) = ( meanrad_up_tl  -        &         
         & meanrad_up * (transmission_tl % tau_layer(lev,ist,i) * transmission % tau_layer(lev-1,ist,i)+ &
         & transmission % tau_layer(lev,ist,i) * transmission_tl % tau_layer(lev-1,ist,i)) / &
         & tau_prod ) / tau_prod 

        !            rad_dwn_tl(lev,ist) = ( meanrad_up_tl  -                                           &
        !                 & meanrad_up * ( transmission_tl % tau_layer(lev,ist,i)           * &
        !                 & transmission % tau_layer(lev-1,ist,i)                           + &
        !                 & transmission % tau_layer(lev,ist,i)                             * &
        !                 & transmission_tl % tau_layer(lev-1,ist,i))                       / &
        !                 & tau_prod )                                                            / &
        !                 & tau_prod 
      Else
        !             rad_dwn_tl(lev,ist) = 0.0_JPRB
        v1(i,lev,1) = 0.0_JPRB
        v1(i,lev,2) = 0.0_JPRB
      End If
      zdown_tl(lev,ist,i) = zdown_tl(lev-1,ist,i) + v1(i,lev,2)
      !-----------------------------------------------------------------------------------------
    Endif
    rad_up_tl_chan(i,lev,ist)=rad_up_tl(lev,ist)
    rad_dwn_tl_chan(i,lev,ist)=rad_dwn_tl(lev,ist)
  End Do
End Do
Do i = 1, nchannels
  prof=lprofiles(i)
  chan=channels(i)
  do ist=1,ircld%nstream(prof)
    Do lev = 2 , profiles(1) % nlevels

      if(.not. rt8_mode)then

        !---The optical depth cannot be computed for this layer so that the average---------------
        !   source function is used for the layer

        if(transmission % tau_layer(lev-1,ist,i)>=0.and.                         &
         & transmission % tau_layer(lev,ist,i)<0)then 
          rad_up_tl(lev,ist) = 0.5_JPRB *((( auxrad%layer(lev,i)  + auxrad%layer(lev-1,i))* &
           & ( transmission_tl % tau_layer(lev-1,ist,i)                        - &
           & transmission_tl % tau_layer(lev,ist,i) ))                         + &
           & (( rad_layer_tl(lev,i)   + rad_layer_tl(lev-1,i))                 * &
           & ( transmission % tau_layer(lev-1,ist,i)                           - &
           & transmission % tau_layer(lev,ist,i)    ))) 

          rad_dwn_tl(lev,ist) = 0.0_JPRB
        else
          !-----------------------------------------------------------------------------------------
          if(transmission %od_singlelayer(lev,ist,i)<min_od.OR.                  &
           & (transmission % tau_layer(lev-1,ist,i)                           - &
           & transmission % tau_layer(lev,ist,i))<min_od)THEN 

            rad_up_tl(lev,ist) = 0._JPRB
            rad_dwn_tl(lev,ist) = 0.0_JPRB
          else

            od_singlelayer_r=1.0_JPRB/transmission % od_singlelayer(lev,ist,i)
            dtau_lay = &
             & (transmission % tau_layer(lev-1,ist,i)               - &
             &  transmission % tau_layer(lev  ,ist,i) ) 
            daux_lay = (auxrad%layer(lev,i)-auxrad%layer(lev-1,i))
            dtau_lay_tl = &
             & (transmission_tl % tau_layer(lev-1,ist,i)               - &
             &  transmission_tl % tau_layer(lev  ,ist,i) ) 
            daux_lay_tl = (rad_layer_tl(lev,i)-rad_layer_tl(lev-1,i))
            B1_TL=rad_layer_tl(lev-1,i)*dtau_lay                                 + &
             & auxrad%layer(lev-1,i)*dtau_lay_tl

            B2_TL=daux_lay_tl*transmission % tau_layer(lev,ist,i) + &
             & transmission_tl % tau_layer(lev,ist,i)*daux_lay

            od_singlelayer_r_tl = -transmission_tl % od_singlelayer(lev,ist,i) * &
             & od_singlelayer_r**2

            B3_TL=daux_lay_tl*dtau_lay*od_singlelayer_r + &
             & daux_lay*dtau_lay_tl*od_singlelayer_r    + &
             & daux_lay*dtau_lay*od_singlelayer_r_tl

            rad_up_tl(lev,ist)   = (B1_TL-B2_TL+B3_TL)

            If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
              tau_layer_r=1.0_JPRB/transmission % tau_layer(lev,ist,i)
              tau_layer_rm1=1.0_JPRB/transmission % tau_layer(lev-1,ist,i)
              tau_layer_r_tl = -transmission_tl % tau_layer(lev,ist,i) * &
               & tau_layer_r**2
              tau_layer_rm1_tl = -transmission_tl % tau_layer(lev-1,ist,i) * &
               & tau_layer_rm1**2
              B1_2 = auxrad%layer(lev-1,i)     * &
               & dtau_lay
              B2_2 =                             &
               & daux_lay * &
               & transmission % tau_layer(lev,ist,i) 

              B3_2 =                            &
               & daux_lay     * &
               & dtau_lay     * &
               & od_singlelayer_r
              rad_dwn_tl(lev,ist) =B1_TL*(tau_layer_rm1* &
               & tau_layer_r)                       - &
               & B3_TL*(tau_layer_rm1               * &
               & tau_layer_r)                       + &
               & B2_TL*(tau_layer_r**2)             + &
               & (B1_2-B3_2)                        * &
               & (tau_layer_rm1_tl             * &
               & tau_layer_r                        + &
               & tau_layer_r_tl                * &
               & tau_layer_rm1)                     + &
               & B2_2                               * &
               & tau_layer_r_tl                * &
               & 2._JPRB*tau_layer_r

            else
              rad_dwn_tl(lev,ist) = 0.0_JPRB
            End If

          endif
        endif

        !---Scattering of the solar beam----------------------------------------------------------

        if(addaerosl.OR.addclouds)then
          if(profiles(prof)%addsolar)then
            if(coef%ss_val_chn(chan)==1)then

              !----------------Upward single scattering of the solar beam-------------------------------

              fac1_2_tl=                               &
               & coef % ss_solar_spectrum(chan)                                      * &
               & transmission_scatt_ir_stream_tl%azphacup(ist,i,lev)*z4pi_r 


              fac2_2_tl=                               &
               & transmission_scatt_ir_stream_tl%ssa(ist,i,lev) 

              fac3_2_tl=                               &
               & (raytracing_tl%pathsat(lev,prof)*raytracing%pathsun(lev,prof)     - &
               & raytracing%pathsat(lev,prof)*raytracing_tl%pathsun(lev,prof))     / &
               & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

              fac4_2_tl=                               &
               & -transmission_tl % odsun_singlelayer(lev,ist,i)               * &
               & exp(-transmission % odsun_singlelayer(lev,ist,i)) 


              fac5_2_tl=                               &
               & -transmission_tl % od_singlelayer(lev,ist,i)                  * &
               & exp(-transmission % od_singlelayer(lev,ist,i)) 

              fac6_2_tl=                               &
               & coef % ss_solar_spectrum(chan)                                      * &
               & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lev)*z4pi_r 

              rad_up_tl(lev,ist)    =   rad_up_tl(lev,ist)+                     &
               & fac1_2_tl                          *  &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac3_2(lev,ist,i)                             * &
               & (transmission % tausun_layer(lev-1,ist,i)                   - &
               & transmission % tausun_layer(lev,ist,i))                     + &
               & fac2_2_tl                          * &
               & auxrad_stream%fac1_2(lev,ist,i)                             * &
               & auxrad_stream%fac3_2(lev,ist,i)                             * &
               & (transmission % tausun_layer(lev-1,ist,i)                   - &
               & transmission % tausun_layer(lev,ist,i))                     + &
               & fac3_2_tl                            * &
               & auxrad_stream%fac1_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & (transmission % tausun_layer(lev-1,ist,i)                   - &
               & transmission % tausun_layer(lev,ist,i))                     + &
               & (transmission_tl % tausun_layer(lev-1,ist,i)                - &
               & transmission_tl % tausun_layer(lev,ist,i))                  * &
               & auxrad_stream%fac1_2(lev,ist,i)                             * &
               & auxrad_stream%fac2_2(lev,ist,i)                             * &
               & auxrad_stream%fac3_2(lev,ist,i) 

              !-------------------Downward single scattering of the solar beam--------------------------

              if(raytracing%pathsat(lev,prof) /=                                     &
               & raytracing%pathsun(lev,prof))then 

                fac7_2_tl=                             &
                 & (raytracing%pathsun(lev,prof)*raytracing_tl%pathsat(lev,prof)   - &
                 & raytracing_tl%pathsun(lev,prof)*raytracing%pathsat(lev,prof))  / &
                 & (raytracing%pathsun(lev,prof)-raytracing%pathsat(lev,prof))**2 


              if(transmission %tau_layer(lev,ist,i)>min_tau)then
                rad_dwn_tl(lev,ist)  = rad_dwn_tl(lev,ist)+                     &
                 & fac6_2_tl                          * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac7_2(lev,ist,i)                           * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                          - &
                 & auxrad_stream%fac4_2(lev,ist,i))                          * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & fac2_2_tl                          * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac7_2(lev,ist,i)                           * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                          - &
                 & auxrad_stream%fac4_2(lev,ist,i))                          * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & fac7_2_tl                          * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                          - &
                 & auxrad_stream%fac4_2(lev,ist,i))                          * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & fac5_2_tl                          * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac7_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       - &
                 & fac4_2_tl                          * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac7_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & transmission_tl %tausun_layer(lev-1,ist,i)                  * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac7_2(lev,ist,i)                           * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                          - &
                 & auxrad_stream%fac4_2(lev,ist,i))                          / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       - &
                 & transmission_tl %tau_layer(lev-1,ist,i)                     * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac7_2(lev,ist,i)                           * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                          - &
                 & auxrad_stream%fac4_2(lev,ist,i))                          * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)**2                  * &
                 & transmission %tau_layer(lev,ist,i))                       - &
                 & transmission_tl %tau_layer(lev,ist,i)                       * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac7_2(lev,ist,i)                           * &
                 & (auxrad_stream%fac5_2(lev,ist,i)                          - &
                 & auxrad_stream%fac4_2(lev,ist,i))                          * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i)**2) 
              else
                 rad_dwn_tl(lev,ist)=0._jprb
              endif
              else
              if(transmission %tau_layer(lev,ist,i)>min_tau)then
                rad_dwn_tl(lev,ist)  =   rad_dwn_tl(lev,ist)                 + &
                 & fac6_2_tl                          * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac4_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   * &
                 & transmission % odsun_singlelayer(lev,ist,i)               / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & fac2_2_tl                          * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac4_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   * &
                 & transmission % odsun_singlelayer(lev,ist,i)               / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & fac4_2_tl                          * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   * &
                 & transmission % odsun_singlelayer(lev,ist,i)               / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & transmission_tl %tausun_layer(lev-1,ist,i)                  * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac4_2(lev,ist,i)                           * &
                 & transmission % odsun_singlelayer(lev,ist,i)               / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       + &
                 & transmission_tl % odsun_singlelayer(lev,ist,i)              * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac4_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i))                       - &
                 & transmission_tl %tau_layer(lev-1,ist,i)                     * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac4_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   * &
                 & transmission % odsun_singlelayer(lev,ist,i)               / &
                 & (transmission %tau_layer(lev-1,ist,i)**2                  * &
                 & transmission %tau_layer(lev,ist,i))                       - &
                 & transmission_tl %tau_layer(lev,ist,i)                       * &
                 & auxrad_stream%fac6_2(lev,ist,i)                           * &
                 & auxrad_stream%fac2_2(lev,ist,i)                           * &
                 & auxrad_stream%fac4_2(lev,ist,i)                           * &
                 & transmission %tausun_layer(lev-1,ist,i)                   * &
                 & transmission % odsun_singlelayer(lev,ist,i)               / &
                 & (transmission %tau_layer(lev-1,ist,i)                     * &
                 & transmission %tau_layer(lev,ist,i)**2) 
              else
                 rad_dwn_tl(lev,ist)=0._jprb
              endif

              endif
            endiF
          endif
        endif

      Else

        !--Old code layer mean--------------------------------------------------------------------

        meanrad_up = 0.5_JPRB * ( auxrad%layer(lev,i)   + auxrad%layer(lev-1,i) )    * &
         & (transmission % tau_layer(lev-1,ist,i)                              - &
         & transmission % tau_layer(lev,ist,i)   ) 

        meanrad_up_tl = 0.5_JPRB *((( auxrad%layer(lev,i)  + auxrad%layer(lev-1,i))  * &
         & ( transmission_tl % tau_layer(lev-1,ist,i)                          - &
         & transmission_tl % tau_layer(lev,ist,i) ))                           + &
         & (( rad_layer_tl(lev,i)   + rad_layer_tl(lev-1,i))                         * &
         & ( transmission % tau_layer(lev-1,ist,i)                             - &
         & transmission % tau_layer(lev,ist,i)    ))) 
        zup_tl(lev,ist,i) = zup_tl(lev-1,ist,i) + meanrad_up_tl             ! RWS

        If ( transmission % tau_layer(lev,ist,i) > min_tau ) Then
          tau_prod = transmission % tau_layer(lev,ist,i)                       * &
           & transmission % tau_layer(lev-1,ist,i)          
          v1(i,lev,1) = meanrad_up / tau_prod               !RWS
          v1(i,lev,2) = ( meanrad_up_tl  -        &         
           & meanrad_up * (transmission_tl % tau_layer(lev,ist,i) * transmission % tau_layer(lev-1,ist,i)+ &
           & transmission % tau_layer(lev,ist,i) * transmission_tl % tau_layer(lev-1,ist,i)) / &
           & tau_prod ) / tau_prod 

          !            rad_dwn_tl(lev,ist) = ( meanrad_up_tl  -                                           &
          !                 & meanrad_up * ( transmission_tl % tau_layer(lev,ist,i)           * &
          !                 & transmission % tau_layer(lev-1,ist,i)                           + &
          !                 & transmission % tau_layer(lev,ist,i)                             * &
          !                 & transmission_tl % tau_layer(lev-1,ist,i))                       / &
          !                 & tau_prod )                                                            / &
          !                 & tau_prod 
        Else
          !             rad_dwn_tl(lev,ist) = 0.0_JPRB
          v1(i,lev,1) = 0.0_JPRB
          v1(i,lev,2) = 0.0_JPRB
        End If
        zdown_tl(lev,ist,i) = zdown_tl(lev-1,ist,i) + v1(i,lev,2)
        !-----------------------------------------------------------------------------------------
      Endif
      rad_up_tl_chan(i,lev,ist)=rad_up_tl(lev,ist)
      rad_dwn_tl_chan(i,lev,ist)=rad_dwn_tl(lev,ist)
    End Do
  End Do
End Do

ist=0
If (.not. rt8_mode)Then
#ifdef RTTOV_ARCH_VECTOR
  Do lev = 2, profiles(1) % nlevels
    !cdir nodep
    Do i=1,nchannels
      prof=lprofiles(i)
      chan=channels(i)
#else
  Do i=1,nchannels
    prof=lprofiles(i)
    chan=channels(i)
    Do lev = 2, profiles(1) % nlevels
#endif
      zup_tl(lev,ist,i) =                                 &
       & zup_tl(lev-1,ist,i) + rad_up_tl_chan(i,lev,ist)
      zdown_tl(lev,ist,i) =                               &
       & zdown_tl(lev-1,ist,i) + rad_dwn_tl_chan(i,lev,ist)
      if(addaerosl.OR.addclouds)then
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then
            if(auxrad_stream%down_ref(ist,lev,i)<0._jprb)then
              zdown_tl(lev,ist,i)=0._jprb
            endif
          endif
        endif
      endif
    EndDo
  end do
Endif
Do i=1,nchannels
  prof=lprofiles(i)
  chan=channels(i)
  If (.not. rt8_mode)Then
    Do ist=1,ircld%nstream(prof)
      Do lev = 2, profiles(1) % nlevels
        zup_tl(lev,ist,i) =                                 &
         & zup_tl(lev-1,ist,i) + rad_up_tl_chan(i,lev,ist)
        zdown_tl(lev,ist,i) =                               &
         & zdown_tl(lev-1,ist,i) + rad_dwn_tl_chan(i,lev,ist)
        if(addaerosl.OR.addclouds)then
          if(profiles(prof)%addsolar)then
            if(coef%ss_val_chn(chan)==1)then
              if(auxrad_stream%down_ref(ist,lev,i)<0._jprb)then
                zdown_tl(lev,ist,i)=0._jprb
              endif
            endif
          endif
        endif
      end do
    end do
  Endif
EndDo


Do i=1,nchannels
  prof=lprofiles(i)
  chan=channels(i)
  lev = iv3(i)
  !   aux     => aux_prof(    lprofiles(i) )
  !   aux_tl  => aux_prof_tl( lprofiles(i) )
  cfraction(i)       = aux_prof(    lprofiles(i) )%cfraction
  cfraction_tl(i)    = aux_prof_tl( lprofiles(i) )%cfraction
EndDo

!---------------------------------------------------------------------------------------
!2.3 near-surface layer
!---------------------------------------------------------------------------------------
! add upward and downward parts
ist=0
!cdir nodep
Do i=1,nchannels
  prof=lprofiles(i)
  chan=channels(i)
  lev=iv3(i)

  if(pfraction(i)<0)then
    lev1=iv3(i)
  else
    lev1=iv3(i)+1
  endif

  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
  If(.not. rt8_mode)then

    if(transmission % tau_layer(lev,ist,i)>=0._JPRB.and.                          &
     & transmission % tau_surf(ist,i)<0._JPRB)then 

      meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) ) * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i) )   

      meanrad_up_tl = 0.5_JPRB *((( rad_surfair_tl(i)  + rad_layer_tl(lev,i) )        * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i)         ))                            + &
       & (( auxrad%surfair(i)     + auxrad%layer(lev,i)    )                        *  &
       & ( transmission_tl % tau_layer(lev,ist,i)                             - &
       & transmission_tl % tau_surf(ist,i)      ))) 

      If ( transmission % tau_surf(ist,i) > min_tau ) Then
        tau_prod = transmission % tau_layer(lev,ist,i)                          * &
         & transmission % tau_surf(ist,i)  
        rad_tmp = meanrad_up / ( transmission % tau_layer(lev,ist,i)         * &
         & transmission % tau_surf(ist,i) ) 
        rad_tmp_tl = ( meanrad_up_tl                                               - &
         & meanrad_up * ( transmission_tl % tau_layer(lev,ist,i)              * &
         & transmission % tau_surf(ist,i)                                     + &
         & transmission % tau_layer(lev,ist,i)                                * &
         & transmission_tl % tau_surf(ist,i)) /tau_prod ) /tau_prod 
      Else
        rad_tmp    = 0.0_JPRB
        rad_tmp_tl = 0.0_JPRB
      End If

      meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp
      meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl

      meanrad_up_tl = zup_tl(lev,ist,i) + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

    else
      if(transmission%od_sfrac(ist,i)<min_od .OR.                                 &
       & ((transmission % tau_layer(lev,ist,i)                                 - &
       & transmission % tau_surf(ist,i))<min_od))THEN 

        rad_tmp = 0.0_JPRB
        meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp

        meanrad_up_tl     = 0.0_JPRB 
        rad_tmp_tl= 0.0_JPRB

        meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl
        meanrad_up_tl   = zup_tl(lev,ist,i)   + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

      else
        B1_3=                       auxrad%layer(lev,i)               * &
         & (transmission % tau_layer(lev,ist,i)  - &
         & transmission % tau_surf(ist,i)) 

        B2_3=                             (auxrad%surfair(i)                - &
         & auxrad%layer(lev,i))                        * &
         & transmission % tau_surf(ist,i) 

        B3_3=                             (auxrad%surfair(i)                - &
         & auxrad%layer(lev,i))             * &
         & (transmission % tau_layer(lev,ist,i)                   - &
         & transmission % tau_surf(ist,i))                       / &
         & (transmission %od_sfrac (ist,i)) 



        B1_TL=rad_layer_tl(lev,i)                                                     * &
         & (transmission % tau_layer(lev,ist,i)                                 - &
         & transmission % tau_surf(ist,i))                                      + &
         & transmission_tl % tau_layer(lev,ist,i)*auxrad%layer(lev,i)           - &
         & transmission_tl % tau_surf(ist,i)*auxrad%layer(lev,i) 

        B2_TL=rad_surfair_tl(i)*transmission % tau_surf(ist,i)                  - &
         & rad_layer_tl(lev,i)*transmission % tau_surf(ist,i)                   + &
         & transmission_tl % tau_surf(ist,i)                                    * &
         & (auxrad%surfair(i)-auxrad%layer(lev,i)) 

        B3_TL=rad_surfair_tl(i)                                                       * &
         & (transmission % tau_layer(lev,ist,i)                                 - &
         & transmission % tau_surf(ist,i))                                      / &
         & (transmission %od_sfrac (ist,i))                                     - &
         & rad_layer_tl(lev,i)                                                        * &
         & (transmission % tau_layer(lev,ist,i)                                 - &
         & transmission % tau_surf(ist,i))                                      / &
         & (transmission %od_sfrac (ist,i))                                     + &
         & transmission_tl % tau_layer(lev,ist,i)                               * &
         & (auxrad%surfair(i)-auxrad%layer(lev,i))                                    / &
         & (transmission %od_sfrac (ist,i))                                     - &
         & transmission_tl % tau_surf(ist,i)                                    * &
         & (auxrad%surfair(i)-auxrad%layer(lev,i))                                    / &
         & (transmission %od_sfrac (ist,i))                                     - &
         & transmission_tl %od_sfrac (ist,i)                                    * &
         & (auxrad%surfair(i)-auxrad%layer(lev,i))                                    * &
         & (transmission % tau_layer(lev,ist,i)                                 - &
         & transmission % tau_surf(ist,i))                                      / &
         & (transmission %od_sfrac (ist,i)**2) 

        meanrad_up=B1_3-B2_3+B3_3 

        meanrad_up_tl = B1_TL-B2_TL+B3_TL

        IF (transmission % tau_surf(ist,i) > min_tau) THEN

          rad_tmp= (B1_3-B3_3)                                       / &
           & (transmission % tau_layer(lev,ist,i)                    * &
           & transmission % tau_surf(ist,i))                         + &
           & B2_3                                / &
           & (transmission % tau_surf(ist,i))**2 

          rad_tmp_tl=                                                              + &
           & B1_TL/(transmission % tau_layer(lev,ist,i)                          * &
           & transmission % tau_surf(ist,i))                                     - &
           & B3_TL/(transmission % tau_layer(lev,ist,i)                          * &
           & transmission % tau_surf(ist,i))                                     + &
           & B2_TL/(transmission % tau_surf(ist,i))**2                           - &
           & transmission_tl % tau_surf(ist,i)*2*B2_3 / &
           & (transmission % tau_surf(ist,i))**3                                 - &
           & transmission_tl % tau_layer(lev,ist,i)                              * &
           & (B1_3-B3_3)         / &
           & (transmission % tau_layer(lev,ist,i)**2                             * &
           & transmission % tau_surf(ist,i))                                     - &
           & transmission_tl % tau_surf(ist,i)*(B1_3  - &
           & B3_3)                                          / &
           & (transmission % tau_layer(lev,ist,i)                                * &
           & transmission % tau_surf(ist,i)**2) 
        ELSE
          rad_tmp=0._JPRB
          rad_tmp_tl=0._JPRB
        ENDIF

        meanrad_down    = auxrad_stream%down(ist,lev,i)   + rad_tmp

        meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl
        meanrad_up_tl   = zup_tl(lev,ist,i)   + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

      Endif
    endif

    !---Scattering of the solar beam----------------------------------------------------------
    if(addaerosl.or.addclouds)then
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then

          !--------------Upward single scattering of the solar beam---------------------------------

          fac1_3_tl=                                     &
           & coef % ss_solar_spectrum(chan)                                       * &
           & transmission_scatt_ir_stream_tl%azphacup(ist,i,lev)*z4pi_r 

          fac2_3_tl=                                     &
           & transmission_scatt_ir_stream_tl%ssa(ist,i,lev) 

          fac3_3_tl=                                     &
           & (raytracing_tl%pathsat(lev,prof)*raytracing%pathsun(lev,prof)      - &
           & raytracing%pathsat(lev,prof)*raytracing_tl%pathsun(lev,prof))      / &
           & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

          fac4_3_tl=                                     &
           & -transmission_tl % odsun_sfrac(ist,i)                          * &
           & exp(-transmission % odsun_sfrac(ist,i)) 

          fac5_3_tl=                                     &
           & -transmission_tl % od_sfrac(ist,i)                             * &
           & exp(-transmission % od_sfrac(ist,i)) 


          fac6_3_tl=                                     &
           & coef % ss_solar_spectrum(chan)                                 * &
           & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lev)*z4pi_r 

          meanrad_up_tl   = meanrad_up_tl                                     + &
           &fac1_3_tl                                 * &
           & auxrad_stream%fac2_3(ist,i)                                  * &
           & auxrad_stream%fac3_3(ist,i)                                  * &
           & (transmission % tausun_layer(lev,ist,i)                      - &
           & transmission % tausun_surf(ist,i))                           + &
           & fac2_3_tl                                 * &
           & auxrad_stream%fac1_3(ist,i)                                  * &
           & auxrad_stream%fac3_3(ist,i)                                  * &
           & (transmission % tausun_layer(lev,ist,i)                      - &
           & transmission % tausun_surf(ist,i))                           + &
           & fac3_3_tl                                 * &
           & auxrad_stream%fac1_3(ist,i)                                  * &
           & auxrad_stream%fac2_3(ist,i)                                  * &
           & (transmission % tausun_layer(lev,ist,i)                      - &
           & transmission % tausun_surf(ist,i))                           + &
           & (transmission_tl % tausun_layer(lev,ist,i)                     - &
           & transmission_tl % tausun_surf(ist,i))                          * &
           & auxrad_stream%fac1_3(ist,i)                                  * &
           & auxrad_stream%fac2_3(ist,i)                                  * &
           & auxrad_stream%fac3_3(ist,i) 
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
          if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

          !--------------Downward single scattering of the solar beam-------------------------------

          if(raytracing%pathsat(lev1,prof) /=                                     &
           & raytracing%pathsun(lev1,prof))then 

            if(transmission %tau_layer(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+auxrad_stream%fac6_3(ist,i)           * &
             & auxrad_stream%fac2_3(ist,i)                              * &
             & auxrad_stream%fac7_3(ist,i)                              * &
             & (auxrad_stream%fac5_3(ist,i)                             - &
             & auxrad_stream%fac4_3(ist,i))                             * &
             & transmission %tausun_layer(lev,ist,i)                    / &
             & (transmission %tau_layer(lev,ist,i)                      * &
             & transmission %tau_surf(ist,i)) 
            endif
            meanrad_down_ref=meanrad_down

            if(meanrad_down<0._jprb)then
              meanrad_down=0._jprb
            endif

            fac7_3_tl=                                   &
             & (raytracing%pathsun(lev1,prof)*raytracing_tl%pathsat(lev1,prof) - &
             & raytracing_tl%pathsun(lev1,prof)*raytracing%pathsat(lev1,prof))/ &
             & (raytracing%pathsun(lev1,prof)-raytracing%pathsat(lev1,prof))**2 

            if(transmission %tau_layer(lev,ist,i)>min_tau)then
            meanrad_down_tl=meanrad_down_tl                                     + &
             & fac6_3_tl                              * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac7_3(ist,i)                               * &
             & (auxrad_stream%fac5_3(ist,i)                              - &
             & auxrad_stream%fac4_3(ist,i))                              * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & fac2_3_tl                              * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac7_3(ist,i)                               * &
             & (auxrad_stream%fac5_3(ist,i)                              - &
             & auxrad_stream%fac4_3(ist,i))                              * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & fac7_3_tl                              * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & (auxrad_stream%fac5_3(ist,i)                              - &
             & auxrad_stream%fac4_3(ist,i))                              * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & fac5_3_tl                              * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac7_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            - &
             & fac4_3_tl                              * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac7_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & transmission_tl %tausun_layer(lev,ist,i)                    * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac7_3(ist,i)                               * &
             & (auxrad_stream%fac5_3(ist,i)                              - &
             & auxrad_stream%fac4_3(ist,i))                              / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            - &
             & transmission_tl %tau_layer(lev,ist,i)                       * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac7_3(ist,i)                               * &
             & (auxrad_stream%fac5_3(ist,i)                              - &
             & auxrad_stream%fac4_3(ist,i))                              * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)**2                    * &
             & transmission %tau_surf(ist,i))                            - &
             & transmission_tl %tau_surf(ist,i)                            * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac7_3(ist,i)                               * &
             & (auxrad_stream%fac5_3(ist,i)                              - &
             & auxrad_stream%fac4_3(ist,i))                              * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i)**2) 
            endif
            if(meanrad_down_ref<0._jprb)then
              meanrad_down_tl=0._jprb
            endif

          else
            if(transmission %tau_layer(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+  auxrad_stream%fac6_3(ist,i)         * &
             & auxrad_stream%fac2_3(ist,i)                              * &
             & auxrad_stream%fac4_3(ist,i)                              * &
             & transmission %tausun_layer(lev,ist,i)                    * &
             & transmission % odsun_sfrac(ist,i)                        / &
             & (transmission %tau_layer(lev,ist,i)                      * &
             & transmission %tau_surf(ist,i)) 
             endif
            meanrad_down_ref=meanrad_down

            if(meanrad_down<0._jprb)then
              meanrad_down=0._jprb
            endif

            if(transmission %tau_layer(lev,ist,i)>min_tau)then
            meanrad_down_tl=meanrad_down_tl                                   + &
             & fac6_3_tl                              * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac4_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     * &
             & transmission % odsun_sfrac(ist,i)                         / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & fac2_3_tl                              * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac4_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     * &
             & transmission % odsun_sfrac(ist,i)                         / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & fac4_3_tl                              * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     * &
             & transmission % odsun_sfrac(ist,i)                         / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & transmission_tl %tausun_layer(lev,ist,i)                    * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac4_3(ist,i)                               * &
             & transmission % odsun_sfrac(ist,i)                         / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            + &
             & transmission_tl % odsun_sfrac(ist,i)                        * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac4_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i))                            - &
             & transmission_tl %tau_layer(lev,ist,i)                       * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac4_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     * &
             & transmission % odsun_sfrac(ist,i)                         / &
             & (transmission %tau_layer(lev,ist,i)**2                    * &
             & transmission %tau_surf(ist,i))                            - &
             & transmission_tl %tau_surf(ist,i)                            * &
             & auxrad_stream%fac6_3(ist,i)                               * &
             & auxrad_stream%fac2_3(ist,i)                               * &
             & auxrad_stream%fac4_3(ist,i)                               * &
             & transmission %tausun_layer(lev,ist,i)                     * &
             & transmission % odsun_sfrac(ist,i)                         / &
             & (transmission %tau_layer(lev,ist,i)                       * &
             & transmission %tau_surf(ist,i)**2) 
            endif
            if(meanrad_down_ref<0._jprb)then
              meanrad_down_tl=0._jprb
            endif
          endif

        endif
      endif
    endif
  Else
    !-----------------OLD CODE-------------------------------------------------
    meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) )             * &
     & ( transmission % tau_layer(lev,ist,i)                                - &
     & transmission % tau_surf(ist,i) ) 

    meanrad_up_tl = 0.5_JPRB *((( rad_surfair_tl(i)  + rad_layer_tl(lev,i) )        * &
     & ( transmission % tau_layer(lev,ist,i)                                - &
     & transmission % tau_surf(ist,i)         ))                            + &
     & (( auxrad%surfair(i)     + auxrad%layer(lev,i)    )                        * &
     & ( transmission_tl % tau_layer(lev,ist,i)                             - &
     & transmission_tl % tau_surf(ist,i)      ))) 

    If ( transmission % tau_surf(ist,i) > min_tau ) Then
      tau_prod = transmission % tau_layer(lev,ist,i)                          * &
       & transmission % tau_surf(ist,i) 
      rad_tmp = meanrad_up / ( transmission % tau_layer(lev,ist,i)         * &
       & transmission % tau_surf(ist,i) ) 
      rad_tmp_tl = ( meanrad_up_tl                                               - &
       & meanrad_up * ( transmission_tl % tau_layer(lev,ist,i)              * &
       & transmission % tau_surf(ist,i)                                     + &
       & transmission % tau_layer(lev,ist,i)                                * &
       & transmission_tl % tau_surf(ist,i)) /tau_prod ) /tau_prod 
    Else
      rad_tmp    = 0.0_JPRB
      rad_tmp_tl = 0.0_JPRB
    End If

    meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp
    meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl

    meanrad_up_tl = zup_tl(lev,ist,i) + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb
 
   !--------------------------------------------------------------------------
  Endif

  if(ist==0)then

    rad_tl % clear(i) =                                                              &
     & meanrad_up_tl                                                               + &
     & transmission % tau_surf(ist,i) * ( reflectivity(i)                    * &
     & ( meanrad_down_tl * transmission % tau_surf(ist,i)                    + &
     & 2._JPRB * transmission_tl % tau_surf(ist,i) * meanrad_down )          + &
     & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(ist,i))  

    ! clear sky radiance without reflection term
    ! without surface contribution at this line

    rad_tl % upclear(i) = meanrad_up_tl

    ! reflected clear sky downwelling radiance

    rad_tl % reflclear(i) =  transmission % tau_surf(ist,i)                  * &
     & ( reflectivity(i) * ( meanrad_down_tl * transmission % tau_surf(ist,i)+ &
     & 2.0_JPRB * transmission_tl % tau_surf(ist,i) * meanrad_down )         + &
     & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(ist,i))  

  else
    auxrad_stream_tl%cloudy(ist,i)=                                            &
     & meanrad_up_tl                                                               + &
     & transmission % tau_surf(ist,i) * ( reflectivity(i)                    * &
     & ( meanrad_down_tl * transmission % tau_surf(ist,i)                    + &
     & 2._JPRB * transmission_tl % tau_surf(ist,i) * meanrad_down )          + &
     & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(ist,i)) 
  endif

  zup_tl(aux_prof(prof)%nearestlev_surf,ist,i) = meanrad_up_tl
End Do
Do i=1,nchannels
  prof=lprofiles(i)
  chan=channels(i)
  lev=iv3(i)
  if(pfraction(i)<0)then
    lev1=iv3(i)
  else
    lev1=iv3(i)+1
  endif

  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
  do ist=1,ircld%nstream(prof)

    If(.not. rt8_mode)then

      if(transmission % tau_layer(lev,ist,i)>=0._JPRB.and.                          &
       & transmission % tau_surf(ist,i)<0._JPRB)then 

        meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) ) * &
         & ( transmission % tau_layer(lev,ist,i)                                - &
         & transmission % tau_surf(ist,i) )   

        meanrad_up_tl = 0.5_JPRB *((( rad_surfair_tl(i)  + rad_layer_tl(lev,i) )        * &
         & ( transmission % tau_layer(lev,ist,i)                                - &
         & transmission % tau_surf(ist,i)         ))                            + &
         & (( auxrad%surfair(i)     + auxrad%layer(lev,i)    )                        *  &
         & ( transmission_tl % tau_layer(lev,ist,i)                             - &
         & transmission_tl % tau_surf(ist,i)      ))) 

        If ( transmission % tau_surf(ist,i) > min_tau ) Then
          tau_prod = transmission % tau_layer(lev,ist,i)                          * &
           & transmission % tau_surf(ist,i)  
          rad_tmp = meanrad_up / ( transmission % tau_layer(lev,ist,i)         * &
           & transmission % tau_surf(ist,i) ) 
          rad_tmp_tl = ( meanrad_up_tl                                               - &
           & meanrad_up * ( transmission_tl % tau_layer(lev,ist,i)              * &
           & transmission % tau_surf(ist,i)                                     + &
           & transmission % tau_layer(lev,ist,i)                                * &
           & transmission_tl % tau_surf(ist,i)) /tau_prod ) /tau_prod 
        Else
          rad_tmp    = 0.0_JPRB
          rad_tmp_tl = 0.0_JPRB
        End If

        meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp
        meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl

        meanrad_up_tl = zup_tl(lev,ist,i) + meanrad_up_tl

      else
        if(transmission%od_sfrac(ist,i)<min_od .OR.                                 &
         & ((transmission % tau_layer(lev,ist,i)                                 - &
         & transmission % tau_surf(ist,i))<min_od))THEN 

          rad_tmp = 0.0_JPRB
          meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp

          meanrad_up_tl     = 0.0_JPRB 
          rad_tmp_tl= 0.0_JPRB

          meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl
          meanrad_up_tl   = zup_tl(lev,ist,i)   + meanrad_up_tl

        else
          B1_3=                       auxrad%layer(lev,i)               * &
           & (transmission % tau_layer(lev,ist,i)  - &
           & transmission % tau_surf(ist,i)) 

          B2_3=                             (auxrad%surfair(i)                - &
           & auxrad%layer(lev,i))                        * &
           & transmission % tau_surf(ist,i) 

          B3_3=                             (auxrad%surfair(i)                - &
           & auxrad%layer(lev,i))             * &
           & (transmission % tau_layer(lev,ist,i)                   - &
           & transmission % tau_surf(ist,i))                       / &
           & (transmission %od_sfrac (ist,i)) 



          B1_TL=rad_layer_tl(lev,i)                                                     * &
           & (transmission % tau_layer(lev,ist,i)                                 - &
           & transmission % tau_surf(ist,i))                                      + &
           & transmission_tl % tau_layer(lev,ist,i)*auxrad%layer(lev,i)           - &
           & transmission_tl % tau_surf(ist,i)*auxrad%layer(lev,i) 

          B2_TL=rad_surfair_tl(i)*transmission % tau_surf(ist,i)                  - &
           & rad_layer_tl(lev,i)*transmission % tau_surf(ist,i)                   + &
           & transmission_tl % tau_surf(ist,i)                                    * &
           & (auxrad%surfair(i)-auxrad%layer(lev,i)) 

          B3_TL=rad_surfair_tl(i)                                                       * &
           & (transmission % tau_layer(lev,ist,i)                                 - &
           & transmission % tau_surf(ist,i))                                      / &
           & (transmission %od_sfrac (ist,i))                                     - &
           & rad_layer_tl(lev,i)                                                        * &
           & (transmission % tau_layer(lev,ist,i)                                 - &
           & transmission % tau_surf(ist,i))                                      / &
           & (transmission %od_sfrac (ist,i))                                     + &
           & transmission_tl % tau_layer(lev,ist,i)                               * &
           & (auxrad%surfair(i)-auxrad%layer(lev,i))                                    / &
           & (transmission %od_sfrac (ist,i))                                     - &
           & transmission_tl % tau_surf(ist,i)                                    * &
           & (auxrad%surfair(i)-auxrad%layer(lev,i))                                    / &
           & (transmission %od_sfrac (ist,i))                                     - &
           & transmission_tl %od_sfrac (ist,i)                                    * &
           & (auxrad%surfair(i)-auxrad%layer(lev,i))                                    * &
           & (transmission % tau_layer(lev,ist,i)                                 - &
           & transmission % tau_surf(ist,i))                                      / &
           & (transmission %od_sfrac (ist,i)**2) 

          meanrad_up=B1_3-B2_3+B3_3 

          meanrad_up_tl = B1_TL-B2_TL+B3_TL

          IF (transmission % tau_surf(ist,i) > min_tau) THEN

            rad_tmp= (B1_3-B3_3)                                       / &
             & (transmission % tau_layer(lev,ist,i)                    * &
             & transmission % tau_surf(ist,i))                         + &
             & B2_3                                / &
             & (transmission % tau_surf(ist,i))**2 

            rad_tmp_tl=                                                              + &
             & B1_TL/(transmission % tau_layer(lev,ist,i)                          * &
             & transmission % tau_surf(ist,i))                                     - &
             & B3_TL/(transmission % tau_layer(lev,ist,i)                          * &
             & transmission % tau_surf(ist,i))                                     + &
             & B2_TL/(transmission % tau_surf(ist,i))**2                           - &
             & transmission_tl % tau_surf(ist,i)*2*B2_3 / &
             & (transmission % tau_surf(ist,i))**3                                 - &
             & transmission_tl % tau_layer(lev,ist,i)                              * &
             & (B1_3-B3_3)         / &
             & (transmission % tau_layer(lev,ist,i)**2                             * &
             & transmission % tau_surf(ist,i))                                     - &
             & transmission_tl % tau_surf(ist,i)*(B1_3  - &
             & B3_3)                                          / &
             & (transmission % tau_layer(lev,ist,i)                                * &
             & transmission % tau_surf(ist,i)**2) 
          ELSE
            rad_tmp=0._JPRB
            rad_tmp_tl=0._JPRB
          ENDIF

          meanrad_down    = auxrad_stream%down(ist,lev,i)   + rad_tmp

          meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl
          meanrad_up_tl   = zup_tl(lev,ist,i)   + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

        Endif
      endif

      !---Scattering of the solar beam----------------------------------------------------------
      if(addaerosl.or.addclouds)then
        if(profiles(prof)%addsolar)then
          if(coef%ss_val_chn(chan)==1)then

            !--------------Upward single scattering of the solar beam---------------------------------

            fac1_3_tl=                                     &
             & coef % ss_solar_spectrum(chan)                                       * &
             & transmission_scatt_ir_stream_tl%azphacup(ist,i,lev)*z4pi_r 

            fac2_3_tl=                                     &
             & transmission_scatt_ir_stream_tl%ssa(ist,i,lev) 

            fac3_3_tl=                                     &
             & (raytracing_tl%pathsat(lev,prof)*raytracing%pathsun(lev,prof)      - &
             & raytracing%pathsat(lev,prof)*raytracing_tl%pathsun(lev,prof))      / &
             & (raytracing%pathsat(lev,prof)+raytracing%pathsun(lev,prof))**2 

            fac4_3_tl=                                     &
             & -transmission_tl % odsun_sfrac(ist,i)                          * &
             & exp(-transmission % odsun_sfrac(ist,i)) 

            fac5_3_tl=                                     &
             & -transmission_tl % od_sfrac(ist,i)                             * &
             & exp(-transmission % od_sfrac(ist,i)) 


            fac6_3_tl=                                     &
             & coef % ss_solar_spectrum(chan)                                 * &
             & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lev)*z4pi_r 

            meanrad_up_tl   = meanrad_up_tl                                     + &
             &fac1_3_tl                                 * &
             & auxrad_stream%fac2_3(ist,i)                                  * &
             & auxrad_stream%fac3_3(ist,i)                                  * &
             & (transmission % tausun_layer(lev,ist,i)                      - &
             & transmission % tausun_surf(ist,i))                           + &
             & fac2_3_tl                                 * &
             & auxrad_stream%fac1_3(ist,i)                                  * &
             & auxrad_stream%fac3_3(ist,i)                                  * &
             & (transmission % tausun_layer(lev,ist,i)                      - &
             & transmission % tausun_surf(ist,i))                           + &
             & fac3_3_tl                                 * &
             & auxrad_stream%fac1_3(ist,i)                                  * &
             & auxrad_stream%fac2_3(ist,i)                                  * &
             & (transmission % tausun_layer(lev,ist,i)                      - &
             & transmission % tausun_surf(ist,i))                           + &
             & (transmission_tl % tausun_layer(lev,ist,i)                     - &
             & transmission_tl % tausun_surf(ist,i))                          * &
             & auxrad_stream%fac1_3(ist,i)                                  * &
             & auxrad_stream%fac2_3(ist,i)                                  * &
             & auxrad_stream%fac3_3(ist,i) 

            !--------------Downward single scattering of the solar beam-------------------------------

            if(raytracing%pathsat(lev1,prof) /=                                     &
             & raytracing%pathsun(lev1,prof))then 

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              meanrad_down=meanrad_down+auxrad_stream%fac6_3(ist,i)           * &
               & auxrad_stream%fac2_3(ist,i)                              * &
               & auxrad_stream%fac7_3(ist,i)                              * &
               & (auxrad_stream%fac5_3(ist,i)                             - &
               & auxrad_stream%fac4_3(ist,i))                             * &
               & transmission %tausun_layer(lev,ist,i)                    / &
               & (transmission %tau_layer(lev,ist,i)                      * &
               & transmission %tau_surf(ist,i)) 
              endif 
              meanrad_down_ref=meanrad_down

              if(meanrad_down<0._jprb)then
                meanrad_down=0._jprb
              endif

              fac7_3_tl=                                   &
               & (raytracing%pathsun(lev1,prof)*raytracing_tl%pathsat(lev1,prof) - &
               & raytracing_tl%pathsun(lev1,prof)*raytracing%pathsat(lev1,prof))/ &
               & (raytracing%pathsun(lev1,prof)-raytracing%pathsat(lev1,prof))**2 

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              meanrad_down_tl=meanrad_down_tl                                     + &
               & fac6_3_tl                              * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac7_3(ist,i)                               * &
               & (auxrad_stream%fac5_3(ist,i)                              - &
               & auxrad_stream%fac4_3(ist,i))                              * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & fac2_3_tl                              * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac7_3(ist,i)                               * &
               & (auxrad_stream%fac5_3(ist,i)                              - &
               & auxrad_stream%fac4_3(ist,i))                              * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & fac7_3_tl                              * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & (auxrad_stream%fac5_3(ist,i)                              - &
               & auxrad_stream%fac4_3(ist,i))                              * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & fac5_3_tl                              * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac7_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            - &
               & fac4_3_tl                              * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac7_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & transmission_tl %tausun_layer(lev,ist,i)                    * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac7_3(ist,i)                               * &
               & (auxrad_stream%fac5_3(ist,i)                              - &
               & auxrad_stream%fac4_3(ist,i))                              / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            - &
               & transmission_tl %tau_layer(lev,ist,i)                       * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac7_3(ist,i)                               * &
               & (auxrad_stream%fac5_3(ist,i)                              - &
               & auxrad_stream%fac4_3(ist,i))                              * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)**2                    * &
               & transmission %tau_surf(ist,i))                            - &
               & transmission_tl %tau_surf(ist,i)                            * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac7_3(ist,i)                               * &
               & (auxrad_stream%fac5_3(ist,i)                              - &
               & auxrad_stream%fac4_3(ist,i))                              * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i)**2) 
              endif
              if(meanrad_down_ref<0._jprb)then
                meanrad_down_tl=0._jprb
              endif

            else

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              meanrad_down=meanrad_down+  auxrad_stream%fac6_3(ist,i)         * &
               & auxrad_stream%fac2_3(ist,i)                              * &
               & auxrad_stream%fac4_3(ist,i)                              * &
               & transmission %tausun_layer(lev,ist,i)                    * &
               & transmission % odsun_sfrac(ist,i)                        / &
               & (transmission %tau_layer(lev,ist,i)                      * &
               & transmission %tau_surf(ist,i)) 
               endif
              meanrad_down_ref=meanrad_down

              if(meanrad_down<0._jprb)then
                meanrad_down=0._jprb
              endif

              if(transmission %tau_layer(lev,ist,i)>min_tau)then
              meanrad_down_tl=meanrad_down_tl                                   + &
               & fac6_3_tl                              * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac4_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     * &
               & transmission % odsun_sfrac(ist,i)                         / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & fac2_3_tl                              * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac4_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     * &
               & transmission % odsun_sfrac(ist,i)                         / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & fac4_3_tl                              * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     * &
               & transmission % odsun_sfrac(ist,i)                         / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & transmission_tl %tausun_layer(lev,ist,i)                    * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac4_3(ist,i)                               * &
               & transmission % odsun_sfrac(ist,i)                         / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            + &
               & transmission_tl % odsun_sfrac(ist,i)                        * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac4_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i))                            - &
               & transmission_tl %tau_layer(lev,ist,i)                       * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac4_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     * &
               & transmission % odsun_sfrac(ist,i)                         / &
               & (transmission %tau_layer(lev,ist,i)**2                    * &
               & transmission %tau_surf(ist,i))                            - &
               & transmission_tl %tau_surf(ist,i)                            * &
               & auxrad_stream%fac6_3(ist,i)                               * &
               & auxrad_stream%fac2_3(ist,i)                               * &
               & auxrad_stream%fac4_3(ist,i)                               * &
               & transmission %tausun_layer(lev,ist,i)                     * &
               & transmission % odsun_sfrac(ist,i)                         / &
               & (transmission %tau_layer(lev,ist,i)                       * &
               & transmission %tau_surf(ist,i)**2) 
              endif
              if(meanrad_down_ref<0._jprb)then
                meanrad_down_tl=0._jprb
              endif
            endif

          endif
        endif
      endif
    Else
      !-----------------OLD CODE-------------------------------------------------
      meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%layer(lev,i) )             * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i) ) 

      meanrad_up_tl = 0.5_JPRB *((( rad_surfair_tl(i)  + rad_layer_tl(lev,i) )        * &
       & ( transmission % tau_layer(lev,ist,i)                                - &
       & transmission % tau_surf(ist,i)         ))                            + &
       & (( auxrad%surfair(i)     + auxrad%layer(lev,i)    )                        * &
       & ( transmission_tl % tau_layer(lev,ist,i)                             - &
       & transmission_tl % tau_surf(ist,i)      ))) 

      If ( transmission % tau_surf(ist,i) > min_tau ) Then
        tau_prod = transmission % tau_layer(lev,ist,i)                          * &
         & transmission % tau_surf(ist,i) 
        rad_tmp = meanrad_up / ( transmission % tau_layer(lev,ist,i)         * &
         & transmission % tau_surf(ist,i) ) 
        rad_tmp_tl = ( meanrad_up_tl                                               - &
         & meanrad_up * ( transmission_tl % tau_layer(lev,ist,i)              * &
         & transmission % tau_surf(ist,i)                                     + &
         & transmission % tau_layer(lev,ist,i)                                * &
         & transmission_tl % tau_surf(ist,i)) /tau_prod ) /tau_prod 
      Else
        rad_tmp    = 0.0_JPRB
        rad_tmp_tl = 0.0_JPRB
      End If

      meanrad_down = auxrad_stream%down(ist,lev,i) + rad_tmp
      meanrad_down_tl = zdown_tl(lev,ist,i) + rad_tmp_tl

      meanrad_up_tl = zup_tl(lev,ist,i) + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

      !--------------------------------------------------------------------------
    Endif

    if(ist==0)then

      rad_tl % clear(i) =                                                              &
       & meanrad_up_tl                                                               + &
       & transmission % tau_surf(ist,i) * ( reflectivity(i)                    * &
       & ( meanrad_down_tl * transmission % tau_surf(ist,i)                    + &
       & 2._JPRB * transmission_tl % tau_surf(ist,i) * meanrad_down )          + &
       & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(ist,i))  

      ! clear sky radiance without reflection term
      ! without surface contribution at this line

      rad_tl % upclear(i) = meanrad_up_tl

      ! reflected clear sky downwelling radiance

      rad_tl % reflclear(i) =  transmission % tau_surf(ist,i)                  * &
       & ( reflectivity(i) * ( meanrad_down_tl * transmission % tau_surf(ist,i)+ &
       & 2.0_JPRB * transmission_tl % tau_surf(ist,i) * meanrad_down )         + &
       & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(ist,i))  

    else
      auxrad_stream_tl%cloudy(ist,i)=                                            &
       & meanrad_up_tl                                                               + &
       & transmission % tau_surf(ist,i) * ( reflectivity(i)                    * &
       & ( meanrad_down_tl * transmission % tau_surf(ist,i)                    + &
       & 2._JPRB * transmission_tl % tau_surf(ist,i) * meanrad_down )          + &
       & reflectivity_tl(i) * meanrad_down *  transmission % tau_surf(ist,i)) 
    endif

    zup_tl(aux_prof(prof)%nearestlev_surf,ist,i) = meanrad_up_tl
  Enddo
End Do

!-----------------------
!3. surface contribution
!-----------------------

ist=0
!cdir nodep
Do i = 1, nchannels
  prof=lprofiles(i)
  rad_tl % clear(i) =                                                              &
   & rad_tl % clear(i)                                                              + &
   & auxrad%skin(i) * (emissivity_tl(i) * transmission % tau_surf(ist,i)      + &
   & emissivity(i) * transmission_tl % tau_surf(ist,i))                       + &
   & rad_skin_tl(i) * emissivity(i) * transmission % tau_surf(ist,i) 
End Do
Do i = 1, nchannels
  prof=lprofiles(i)
  do ist=1,ircld%nstream(prof)
    auxrad_stream_tl%cloudy(ist,i)=auxrad_stream_tl%cloudy(ist,i)      + &
     & emissivity_tl(i) * transmission % tau_surf(ist,i) * auxrad%skin(i)       + &
     & transmission_tl % tau_surf(ist,i)*emissivity(i) * auxrad%skin(i)         + &
     & rad_skin_tl(i) *emissivity(i) *transmission % tau_surf(ist,i)
  End Do
End Do


! clear sky radiance without reflection term

!cdir nodep
Do i = 1, nchannels
  prof=lprofiles(i)
  rad_tl % upclear(i)                                                                = &
   & rad_tl % upclear(i)                                                              + &
   & auxrad%skin(i) * (emissivity_tl(i) * transmission % tau_surf(0,i)        + &
   & emissivity(i) * transmission_tl % tau_surf(0,i))                         + &
   & rad_skin_tl(i) * emissivity(i) * transmission % tau_surf(0,i)  

Enddo

!--------------------------------
!4. solar contribution
!--------------------------------

if(coef%fmv_model_ver == 9)then
  ist=0
  !cdir nodep
  Do i=1,nchannels
    prof=lprofiles(i)
    chan=channels(i)
    if(profiles(prof)%addsolar)then
      if(coef%ss_val_chn(chan)==1)then
        if(profiles(prof)%skin%surftype==surftype_sea)then
          if(sunglint(prof)%windsp==0)then
            rad_tl % clear(i)=rad_tl % clear(i)+coef%ss_solar_spectrum(chan) * &
             & sunglint_tl(prof)%glint*transmission % tausun_surf(ist,i)* &
             & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r   + &
             & coef % ss_solar_spectrum(chan) *sunglint(prof)%glint           * &
             & transmission_tl % tausun_surf(ist,i)*fresnrefl(i)     * &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
             & coef % ss_solar_spectrum(chan) *sunglint(prof)%glint           * &
             & transmission % tausun_surf(ist,i)*fresnrefl_tl(i)     * &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

          else
            rad_tl % clear(i) =rad_tl%clear(i)+coef%ss_solar_spectrum(chan)  * &
             & sunglint_tl(prof)%glint*transmission % tausun_surf(ist,i)* &
             & fresnrefl(i)                                                + &
             & coef % ss_solar_spectrum(chan)*sunglint(prof)%glint            * &
             & transmission_tl % tausun_surf(ist,i)*fresnrefl(i)     + &
             & coef % ss_solar_spectrum(chan)*sunglint(prof)%glint            * &
             & transmission % tausun_surf(ist,i)*fresnrefl_tl(i) 
          endif
        else if (profiles(prof)%skin%surftype==surftype_land)then
          rad_tl % clear(i)   = rad_tl % clear(i) + reflectivity_tl(i)       * &
           & transmission%tausun_surf(ist,i)                          * &
           & coef%ss_solar_spectrum(chan)                                   * &
           & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
           & reflectivity(i)*transmission_tl % tausun_surf(ist,i)     * &
           & coef % ss_solar_spectrum(chan)                                 * &
           & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
        endif
      endif
    endif
  enddo
  Do i=1,nchannels
    prof=lprofiles(i)
    chan=channels(i)
    do ist=1,ircld%nstream(prof)
      if(profiles(prof)%addsolar)then
        if(coef%ss_val_chn(chan)==1)then
          if(profiles(prof)%skin%surftype==surftype_sea)then
            if(sunglint(prof)%windsp==0)then
              auxrad_stream_tl%cloudy(ist,i)=                              &
               & auxrad_stream_tl%cloudy(ist,i)         +  &
               & coef % ss_solar_spectrum(chan) * &
               & sunglint_tl(prof)%glint*transmission % tausun_surf(ist,i)* &
               & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r   + &
               & coef % ss_solar_spectrum(chan) *sunglint(prof)%glint           * &
               & transmission_tl % tausun_surf(ist,i)*fresnrefl(i)     * &
               & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
               & coef % ss_solar_spectrum(chan) *sunglint(prof)%glint           * &
               & transmission % tausun_surf(ist,i)*fresnrefl_tl(i)     * &
               & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

            else
              auxrad_stream_tl%cloudy(ist,i)=                              &
               & auxrad_stream_tl%cloudy(ist,i)              + &
               & coef % ss_solar_spectrum(chan)                                 * &
               & sunglint_tl(prof)%glint*transmission % tausun_surf(ist,i)* &
               & fresnrefl(i)                                                + &
               & coef % ss_solar_spectrum(chan)*sunglint(prof)%glint            * &
               & transmission_tl % tausun_surf(ist,i)*fresnrefl(i)     + &
               & coef % ss_solar_spectrum(chan)*sunglint(prof)%glint            * &
               & transmission % tausun_surf(ist,i)*fresnrefl_tl(i) 
            endif
          else if (profiles(prof)%skin%surftype==surftype_land)then
            auxrad_stream_tl%cloudy(ist,i)=                                &
             & auxrad_stream_tl%cloudy(ist,i)            + &
             & reflectivity_tl(i)                                             * &
             & transmission % tausun_surf(ist,i)                        * &
             & coef % ss_solar_spectrum(chan)                                 * &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
             & reflectivity(i)*transmission_tl % tausun_surf(ist,i)     * &
             & coef % ss_solar_spectrum(chan)                                 * &
             & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
          endif
        endif
      endif
    enddo
  enddo
endif

!--------------------------------
!5. cosmic temperature correction
!--------------------------------

!calculate planck function corresponding to tcosmic=2.7k
!deblonde tcosmic for microwave sensors only

If ( addcosmic ) Then
  Do i = 1, nchannels
    prof=lprofiles(i)
    do ist=0,ircld%nstream(prof)
      if(ist==0)then
        rad_tl % clear(i)                                                            = &
         & rad_tl % clear(i) + &
         & reflectivity_tl(i) * auxrad%cosmic(i) * transmission % tau_surf(ist,i)* &
         & transmission % tau_surf(ist,i)                                        + &
         & 2 * reflectivity(i)*auxrad%cosmic(i)*transmission_tl % tau_surf(ist,i)* &
         & transmission % tau_surf(ist,i)  
      else
        auxrad_stream_tl%cloudy(ist,i)=auxrad_stream_tl%cloudy(ist,i)    + &
         & reflectivity_tl(i) * auxrad%cosmic(i) * transmission % tau_surf(ist,i)* &
         & transmission % tau_surf(ist,i)                                        + &
         & 2 * reflectivity(i)*auxrad%cosmic(i)*transmission_tl % tau_surf(ist,i)* &
         & transmission % tau_surf(ist,i) 
      endif
    enddo
  enddo
Endif

!----------------------------------------
!6. calculate cloudy overcast and "simple" cloudy radiances
!----------------------------------------

!---------------------------------------------------
!6.1 Upward part overcast radiance at give cloud top
!---------------------------------------------------
rad_tl % overcast(:,:) = &
 & zup_tl(:,0,:) +&
 & rad_layer_tl(:,:) * transmission % tau_layer(:,0,:) +&
 & auxrad%layer(:,:)    * transmission_tl % tau_layer(:,0,:)

Do i = 1, nchannels
  lev = iv2(i)
  rad_tl % overcast(lev,i) =  zup_tl(lev,0,i)             +&
   & transmission_tl % tau_surf(0,i) * auxrad%surfair(i) +&
   & transmission % tau_surf(0,i)    * rad_surfair_tl(i)
  !--------------------------------------------
  !6.2 Interpolate to given cloud-top pressures
  !--------------------------------------------
  lev  = aux_prof(    lprofiles(i) )% nearestlev_ctp
  p1   = aux_prof(    lprofiles(i) )% pfraction_ctp
  p2   = aux_prof_tl( lprofiles(i) )% pfraction_ctp

  rad_tl % cloudy(i) =&
   & rad_tl%overcast(lev,i)    +&
   & (rad_tl%overcast(lev-1,i) - rad_tl%overcast(lev,i)) * p1 +&
   & (rad%overcast(lev-1,i)    - rad%overcast(lev,i))    * p2

End Do

!-----------------------------------
! 7. Calculate complex cloudy radiances
!-----------------------------------
If(addaerosl.OR.addclouds)then
  rad_tl % cloudy=0.
  Do i = 1, nchannels
    prof=lprofiles(i)
    do ist=1,ircld%nstream(prof)
      if(ist==1)then
        rad_tl % cloudy(i)=auxrad_stream_tl % cloudy(ist,i)                      * &
         & (ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof))         + &
         & ircld_tl%xstr(ist+1,prof)*auxrad_stream % cloudy(ist,i)           - &
         & ircld_tl%xstr(ist,prof)  *auxrad_stream % cloudy(ist,i)
      else
        rad_tl % cloudy(i)=rad_tl % cloudy(i)                                      + &
         & auxrad_stream_tl % cloudy(ist,i)                         * &
         & (ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof))         + &
         & ircld_tl%xstr(ist+1,prof)*auxrad_stream % cloudy(ist,i)           - &
         & ircld_tl%xstr(ist,prof)  *auxrad_stream % cloudy(ist,i)
      endif
    enddo
  End do
  !cdir nodep
  Do i = 1, nchannels
    prof=lprofiles(i)
    rad_tl % cloudy(i)=rad_tl % cloudy(i)+rad_tl % clear(i)*ircld%XSTRCLR(prof)  + &
     & ircld_tl%XSTRCLR(prof) *rad % clear(i)
  End do
Endif
!---------------------------
!8. calculate total radiance
!---------------------------

If(addaerosl.OR.addclouds)then
  rad_tl % total(:) = rad_tl % cloudy(:)
Else
  rad_tl % total(:) = &
   & rad_tl % clear(:) +&
   & cfraction(:)    * ( rad_tl%cloudy(:) - rad_tl%clear(:) ) +&
   & cfraction_tl(:) * ( rad%cloudy(:)    - rad%clear(:) )
Endif

!-----------------------------------------------
!9. convert radiances to brightness temperatures
!-----------------------------------------------

Call rttov_calcbt_tl( &
 & nchannels,     &! in
 & channels,      &! in
 & coef,          &! in
 & rad,           &! in
 & rad_tl     )    ! inout  

IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_TL',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_integrate_tl
