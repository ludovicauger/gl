Subroutine rttov_integrate_tl( &
  & addcosmic,     &! in
  & opts,          &
  & nstreams ,     &! in
  & chanprof,      &! in
  & emissivity,    &! in
  & emissivity_tl,    &! in
  & reflectivity,     &! in
  & reflectivity_tl,  &! in
  & fresnrefl,        &! in
  & fresnrefl_tl,     &! in
  & sunglint,         &! in
  & sunglint_tl,      &! in
  & sun,              &! in
  & transmission_aux,     &! in
  & transmission_aux_tl,  &! in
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
!  1.13    15/07/2009   User defined ToA. Layers distinct from levels. Top-layer
!                       brought into layer looping to shorten code (P.Rayer)
!  1.14    03/11/2009   Transmittances on levels (A Geer)
!  1.15    02/12/2009   Introduced principal component capability. Pathsat, Pathsun and
!                       related quantities are now layer arrays (Marco Matricardi).
!  1.16    05/07/2010   Remove addsolar flag from profiles structure (J Hocking)
!  1.17    14/10/2010   Remove rt8_mode (J Hocking)
!  1.18    14/12/2010   Use traj0_sta%sun array to flag channels for which solar calculations
!                       should be performed (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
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





Use rttov_types, Only :          &
  & rttov_chanprof             , &
  & rttov_coef                 , &
  & rttov_options              , &
  & profile_Type               , &
  & profile_aux                , &
  & transmission_Type_aux      , &
  & transmission_scatt_ir_type , &
  & sunglint_type              , &
  & radiance_Type              , &
  & ircld_type                 , &
  & raytracing_type            , &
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
Type(transmission_Type_aux)          ,Intent(in):: transmission_aux
type(transmission_scatt_ir_type) ,intent(in):: transmission_scatt_ir_stream
Type(ircld_type)                 ,intent(in):: ircld
Type(raytracing_type)            ,intent(in):: raytracing
Type(sunglint_Type)              ,Intent(in):: sunglint
Type(radiance_Type), Intent(in)    :: rad
Type(radiance_aux),  Intent(inout) :: auxrad
Type(radiance_aux),  Intent(inout) :: auxrad_stream

Real(Kind=jprb),                Intent(in)    :: emissivity_tl(size(chanprof))
Real(Kind=jprb),                Intent(in)    :: reflectivity_tl(size(chanprof))
Real(Kind=jprb),                Intent(in)    :: fresnrefl_tl(size(chanprof))
Type(profile_Type),  Intent(in)   :: profiles_tl(size(profiles))
Type(profile_aux) ,  Intent(in)   :: aux_prof_tl
Type(transmission_Type_aux)          ,Intent(in)      :: transmission_aux_tl
type(transmission_scatt_ir_type) ,intent(in)      :: transmission_scatt_ir_stream_tl
Type(ircld_type)                 ,intent(in)      :: ircld_tl
Type(raytracing_type)            ,intent(in)      :: raytracing_tl
Type(radiance_Type)              ,Intent(inout)   :: rad_tl ! in because of mem allocation
Type(sunglint_Type)              ,Intent(in)      :: sunglint_tl
Type(radiance_aux),  Intent(inout) :: auxrad_stream_tl

!INTF_END


#include "rttov_calcbt_tl.intfb.h"
#include "rttov_calcrad_tl.intfb.h"


!local variables:
Real(Kind=jprb) :: rad_tmp,dtau_lay,daux_lay,dtau_lay_tl,daux_lay_tl
Real(Kind=jprb) :: tau_lev_r_tl,tau_lev_rm1_tl,od_singlelayer_r_tl
Real(Kind=jprb) :: meanrad_up
Real(Kind=jprb) :: meanrad_down
Real(Kind=jprb) :: meanrad_down_ref
Real(Kind=jprb) :: rad_tmp_tl
Real(Kind=jprb) :: rad_up_tl(profiles(1) % nlayers,0:nstreams)
Real(Kind=jprb) :: rad_dwn_tl(profiles(1) % nlayers,0:nstreams)
Real(Kind=jprb) :: rad_up_tl_chan(size(chanprof),profiles(1) % nlayers,0:nstreams)
Real(Kind=jprb) :: rad_dwn_tl_chan(size(chanprof),profiles(1) % nlayers,0:nstreams)
Real(Kind=jprb) :: zup_tl(profiles(1) % nlayers,0:nstreams,size(chanprof))
Real(Kind=jprb) :: zdown_tl(profiles(1) % nlayers,0:nstreams,size(chanprof))
Real(Kind=jprb) :: meanrad_up_tl
Real(Kind=jprb) :: meanrad_down_tl
Real(Kind=jprb) :: tau_prod,z4pi_r,pi_r

Real(Kind=jprb) :: cfraction(size(chanprof))
Real(Kind=jprb) :: cfraction_tl(size(chanprof))

Real(Kind=jprb) :: rad_air_tl(profiles(1) % nlevels, size(chanprof))
Real(Kind=jprb) :: rad_surfair_tl(size(chanprof))
Real(Kind=jprb) :: rad_skin_tl(size(chanprof))
Real(Kind=jprb) :: b1_2,b2_2,b3_2
Real(Kind=jprb) :: b1_3,b2_3,b3_3
Real(Kind=jprb) :: b1_tl
Real(Kind=jprb) :: b2_tl
Real(Kind=jprb) :: b3_tl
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

Integer(Kind=jpim) :: i,j,lev,lev1,levm1,lay,lay1,prof,chan,ist
Integer(Kind=jpim) :: pol_id       ! polarisation indice

! Type(profile_aux),   Pointer   :: aux
! Type(profile_aux),   Pointer   :: aux_tl

real(Kind=jprb)    :: p1, p2
real(Kind=jprb)    :: pfraction(size(chanprof))
real(Kind=jprb)    :: tau_lev_r, tau_lev_rm1, od_singlelayer_r

integer(Kind=jpim) :: iv2lev(size(chanprof)), iv3lev(size(chanprof))
integer(Kind=jpim) :: iv2lay(size(chanprof)), iv3lay(size(chanprof))

Real(Kind=jprb) :: tau_lev, tausun_lev
Real(Kind=jprb) :: tau_levm1, tausun_levm1
Real(Kind=jprb) :: tau_lev_tl, tausun_lev_tl
Real(Kind=jprb) :: tau_levm1_tl, tausun_levm1_tl

  Integer(Kind=jpim) :: nchannels  ! Number of radiances computed (channels used * profiles)
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!- End of header --------------------------------------------------------
!-------------------------------------------------------------------------------
! initialise radiance structure cloud flag
! rad_tl % lcloud = addcloud
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_TL',0_jpim,ZHOOK_HANDLE)
  nchannels = size(chanprof)

z4pi_r = 1.0_JPRB/(4._jprb*pi)
pi_r = 1.0_JPRB/pi
!----------------------------
!1. calculate layer radiances
!----------------------------

Call rttov_calcrad_tl( &
  & chanprof,     &! in
  & profiles,     &! in
  & profiles_tl,  &! in
  & coef,         &! in
  & auxrad%skin,     &! in
  & auxrad%surfair,  &! in
  & auxrad%air,    &! in
  & rad_skin_tl,     &! out
  & rad_surfair_tl,  &! out
  & rad_air_tl      ) ! out

rad_tl%clear(:)=0._jprb
auxrad_stream_tl%cloudy=0._jprb

!-------------------------------------
!2. calculate atmospheric contribution
!-------------------------------------
Do i = 1, nchannels
  j   = chanprof(i)%prof
  !    aux     => aux_prof( j )
  !    aux_tl  => aux_prof_tl( j )
  cfraction(i)       = aux_prof % s (j)%cfraction
  cfraction_tl(i)    = aux_prof_tl % s (j)%cfraction
  pfraction(i)       = aux_prof % s (j)%pfraction_surf
  iv2lev(i)          = aux_prof % s (j)%nearestlev_surf        ! highest lev below surf
  iv3lev(i) = iv2lev(i) - 1                                       ! lowest lev above surf
  If ( pfraction(i) < 0.0_JPRB ) iv3lev(i) = iv3lev(i) + 1  ! iv3lev=iv2lev=lowest lev above surf
! same layer as that numbered by  iv2 in RTTOV-9
   iv2lay(i) = iv2lev(i) -1
! same layer as that numbered by  iv3 in RTTOV-9
   iv3lay(i) = iv3lev(i) -1
End Do

ist=0

#ifdef RTTOV_ARCH_VECTOR
Do lay = 1, profiles(1) % nlayers
!cdir nodep
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    chan=chanprof(i)%chan
#else
Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  Do lay = 1, profiles(1) % nlayers
#endif

    levm1=lay
    lev  =lay+1

      tau_lev=transmission_aux % tau_level(lev,ist,i)
      tau_lev_tl=transmission_aux_tl % tau_level(lev,ist,i)

      tau_levm1=transmission_aux % tau_level(levm1,ist,i)
      tau_levm1_tl=transmission_aux_tl % tau_level(levm1,ist,i)

      if(lay > 1 .and. tau_levm1>=0._jprb .and. tau_lev<0._jprb)then
        rad_up_tl(lay,ist) = 0.5_JPRB *((( auxrad%air(lev,i)  + auxrad%air(levm1,i))* &
          & ( tau_levm1_tl - tau_lev_tl ))                         + &
          & (( rad_air_tl(lev,i)   + rad_air_tl(levm1,i))                 * &
          & ( tau_levm1 - tau_lev )))
        rad_dwn_tl(lay,ist) = 0.0_JPRB
      else
        !-----------------------------------------------------------------------------------------
        if(transmission_aux %od_singlelayer(lay,ist,i)<min_od.OR.                  &
          & (tau_levm1 - tau_lev)<min_od)THEN

          rad_up_tl(lay,ist) = 0._JPRB
          rad_dwn_tl(lay,ist) = 0.0_JPRB
          if(lay == 1) then
            zup_tl(lay,ist,i) = 0._JPRB
            zdown_tl(lay,ist,i) = 0.0_JPRB
          endif
        else

      ! linear-in-tau calulation of the source function
          od_singlelayer_r=1.0_JPRB/transmission_aux % od_singlelayer(lay,ist,i)
          dtau_lay = tau_levm1 - tau_lev
          daux_lay = auxrad%air(lev,i)-auxrad%air(levm1,i)
          dtau_lay_tl = tau_levm1_tl - tau_lev_tl
          daux_lay_tl = rad_air_tl(lev,i)-rad_air_tl(levm1,i)
          B1_TL=rad_air_tl(levm1,i)*dtau_lay + auxrad%air(levm1,i)*dtau_lay_tl
          B2_TL=daux_lay_tl*tau_lev + tau_lev_tl*daux_lay

          od_singlelayer_r_tl = -transmission_aux_tl % od_singlelayer(lay,ist,i) * &
            & od_singlelayer_r**2

          B3_TL=daux_lay_tl*dtau_lay*od_singlelayer_r + &
            & daux_lay*dtau_lay_tl*od_singlelayer_r    + &
            & daux_lay*dtau_lay*od_singlelayer_r_tl

          rad_up_tl(lay,ist)   = (B1_TL-B2_TL+B3_TL)
          if(lay ==1) then
            zup_tl(lay,ist,i)   = rad_up_tl(lay,ist)
            rad_up_tl(lay,ist)   = 0._jprb
          endif

          If ( tau_lev > min_tau ) Then
            tau_lev_r=1.0_JPRB/tau_lev
            tau_lev_rm1=1.0_JPRB/tau_levm1
            tau_lev_r_tl = -tau_lev_tl * tau_lev_r**2
            tau_lev_rm1_tl = -tau_levm1_tl * tau_lev_rm1**2
            B1_2 = auxrad%air(levm1,i) * dtau_lay
            B2_2 = daux_lay * tau_lev
            B3_2 =                            &
              & daux_lay     * &
              & dtau_lay     * &
              & od_singlelayer_r
            rad_dwn_tl(lay,ist) =B1_TL*(tau_lev_rm1* &
              & tau_lev_r)                       - &
              & B3_TL*(tau_lev_rm1               * &
              & tau_lev_r)                       + &
              & B2_TL*(tau_lev_r**2)             + &
              & (B1_2-B3_2)                        * &
              & (tau_lev_rm1_tl             * &
              & tau_lev_r                        + &
              & tau_lev_r_tl                * &
              & tau_lev_rm1)                     + &
              & B2_2                               * &
              & tau_lev_r_tl                * &
              & 2._JPRB*tau_lev_r
          if(lay ==1) then
               zdown_tl(lay,ist,i) = rad_dwn_tl(lay,ist)
               rad_dwn_tl(lay,ist) = 0.0_JPRB
             endif
          else
            rad_dwn_tl(lay,ist) = 0.0_JPRB
            if(lay == 1) zdown_tl(lay,ist,i)  =  0.0_JPRB
          End If

        endif
      endif


      !---Scattering of the solar beam----------------------------------------------------------

      if(opts%addaerosl.OR.opts%addclouds)then
        if(sun(i))then

          tausun_lev=transmission_aux % tausun_level(lev,ist,i)
          tausun_lev_tl=transmission_aux_tl % tausun_level(lev,ist,i)

          tausun_levm1=transmission_aux % tausun_level(levm1,ist,i)
          tausun_levm1_tl=transmission_aux_tl % tausun_level(levm1,ist,i)

          !----------------Upward single scattering of the solar beam-------------------------------

          fac1_2_tl=                               &
            & coef % ss_solar_spectrum(chan)                                      * &
            & transmission_scatt_ir_stream_tl%azphacup(ist,i,lay)*z4pi_r


          fac2_2_tl=                               &
            & transmission_scatt_ir_stream_tl%ssa(ist,i,lay)

          fac3_2_tl=                               &
            & (raytracing_tl%pathsat(lay,prof)*raytracing%pathsun(lay,prof)     - &
            & raytracing%pathsat(lay,prof)*raytracing_tl%pathsun(lay,prof))     / &
            & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

          fac4_2_tl=                               &
            & -transmission_aux_tl % odsun_singlelayer(lay,ist,i)               * &
            & exp(-transmission_aux % odsun_singlelayer(lay,ist,i))


          fac5_2_tl=                               &
            & -transmission_aux_tl % od_singlelayer(lay,ist,i)                  * &
            & exp(-transmission_aux % od_singlelayer(lay,ist,i))

          fac6_2_tl=                               &
            & coef % ss_solar_spectrum(chan)                                      * &
            & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lay)*z4pi_r


            rad_up_tl(lay,ist) = rad_up_tl(lay,ist)+                     &
            & fac1_2_tl                          *  &
            & auxrad_stream%fac2_2(lay,ist,i)                             * &
            & auxrad_stream%fac3_2(lay,ist,i)                             * &
            & (tausun_levm1 - tausun_lev)                                 + &
            & fac2_2_tl                          * &
            & auxrad_stream%fac1_2(lay,ist,i)                             * &
            & auxrad_stream%fac3_2(lay,ist,i)                             * &
            & (tausun_levm1 - tausun_lev)                                 + &
            & fac3_2_tl                            * &
            & auxrad_stream%fac1_2(lay,ist,i)                             * &
            & auxrad_stream%fac2_2(lay,ist,i)                             * &
            & (tausun_levm1 - tausun_lev)                                 + &
            & (tausun_levm1_tl - tausun_lev_tl)                           * &
            & auxrad_stream%fac1_2(lay,ist,i)                             * &
            & auxrad_stream%fac2_2(lay,ist,i)                             * &
            & auxrad_stream%fac3_2(lay,ist,i)

          !-------------------Downward single scattering of the solar beam--------------------------

          if(raytracing%pathsat(lay,prof) /=                                     &
            & raytracing%pathsun(lay,prof))then

            fac7_2_tl=                             &
              & (raytracing%pathsun(lay,prof)*raytracing_tl%pathsat(lay,prof)   - &
              & raytracing_tl%pathsun(lay,prof)*raytracing%pathsat(lay,prof))  / &
              & (raytracing%pathsun(lay,prof)-raytracing%pathsat(lay,prof))**2

            if(tau_lev>min_tau)then
            rad_dwn_tl(lay,ist)  = rad_dwn_tl(lay,ist)+ fac6_2_tl        * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac7_2(lay,ist,i)                           * &
              & (auxrad_stream%fac5_2(lay,ist,i)                          - &
              & auxrad_stream%fac4_2(lay,ist,i))                          * &
              & tausun_levm1                   / &
              & (tau_levm1 * tau_lev) + fac2_2_tl           * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac7_2(lay,ist,i)                           * &
              & (auxrad_stream%fac5_2(lay,ist,i)                          - &
              & auxrad_stream%fac4_2(lay,ist,i))                          * &
              & tausun_levm1                   / &
              & (tau_levm1 * tau_lev) + fac7_2_tl           * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & (auxrad_stream%fac5_2(lay,ist,i)                          - &
              & auxrad_stream%fac4_2(lay,ist,i))                          * &
              & tausun_levm1                   / &
              & (tau_levm1 * tau_lev)+ fac5_2_tl            * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac7_2(lay,ist,i)                           * &
              & tausun_levm1                   / &
              & (tau_levm1 * tau_lev) - fac4_2_tl           * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac7_2(lay,ist,i)                           * &
              & tausun_levm1                   / &
              & (tau_levm1 * tau_lev)                       + &
              & tausun_levm1_tl                * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac7_2(lay,ist,i)                           * &
              & (auxrad_stream%fac5_2(lay,ist,i)                          - &
              & auxrad_stream%fac4_2(lay,ist,i))                          / &
              & (tau_levm1 * tau_lev)                       - &
              & tau_levm1_tl * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac7_2(lay,ist,i)                           * &
              & (auxrad_stream%fac5_2(lay,ist,i)                          - &
              & auxrad_stream%fac4_2(lay,ist,i))                          * &
              & tausun_levm1                   / &
              & (tau_levm1**2                  * &
              & tau_lev)                       - &
              & tau_lev_tl                     * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac7_2(lay,ist,i)                           * &
              & (auxrad_stream%fac5_2(lay,ist,i)                          - &
              & auxrad_stream%fac4_2(lay,ist,i))                          * &
              & tausun_levm1                   / &
              & (tau_levm1 * tau_lev**2)
            else
              rad_dwn_tl(lay,ist)=0._jprb
            endif
          else
            if(tau_lev>min_tau)then
            rad_dwn_tl(lay,ist)  =   rad_dwn_tl(lay,ist)                 + &
              & fac6_2_tl                          * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac4_2(lay,ist,i)                           * &
              & tausun_levm1                   * &
              & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
              & (tau_levm1 * tau_lev)                                    + &
              & fac2_2_tl                          * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac4_2(lay,ist,i)                           * &
              & tausun_levm1                   * &
              & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
              & (tau_levm1 * tau_lev)                                     + &
              & fac4_2_tl                          * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & tausun_levm1                       * &
              & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
              & (tau_levm1 * tau_lev)                                     + &
              & tausun_levm1_tl                  * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac4_2(lay,ist,i)                           * &
              & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
              & (tau_levm1 * tau_lev)                                     + &
              & transmission_aux_tl % odsun_singlelayer(lay,ist,i)              * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac4_2(lay,ist,i)                           * &
              & tausun_levm1                  / &
              & (tau_levm1 * tau_lev)                                     - &
              & tau_levm1_tl                  * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac4_2(lay,ist,i)                           * &
              & tausun_levm1                  * &
              & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
              & (tau_levm1**2                  * &
              & tau_lev)                       - &
              & tau_lev_tl                     * &
              & auxrad_stream%fac6_2(lay,ist,i)                           * &
              & auxrad_stream%fac2_2(lay,ist,i)                           * &
              & auxrad_stream%fac4_2(lay,ist,i)                           * &
              & tausun_levm1                   * &
              & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
              & (tau_levm1 * tau_lev**2)
            else
              rad_dwn_tl(lay,ist)=0._jprb
            endif

          endif
        endif
      endif

    rad_up_tl_chan(i,lay,ist)=rad_up_tl(lay,ist)
    rad_dwn_tl_chan(i,lay,ist)=rad_dwn_tl(lay,ist)
  End Do
End Do


Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  do ist=1,ircld%nstream(prof)
    Do lay = 1 , profiles(1) % nlayers

      levm1=lay
      lev  =lay+1

      tau_lev=transmission_aux % tau_level(lev,ist,i)
      tau_lev_tl=transmission_aux_tl % tau_level(lev,ist,i)

      tau_levm1=transmission_aux % tau_level(levm1,ist,i)
      tau_levm1_tl=transmission_aux_tl % tau_level(levm1,ist,i)

      if(lay > 1 .and. tau_levm1>=0._jprb .and. tau_lev<0._jprb)then
        rad_up_tl(lay,ist) = 0.5_JPRB *((( auxrad%air(lev,i)  + auxrad%air(levm1,i))* &
          & ( tau_levm1_tl - tau_lev_tl ))                         + &
          & (( rad_air_tl(lev,i)   + rad_air_tl(levm1,i))                 * &
          & ( tau_levm1 - tau_lev )))
        rad_dwn_tl(lay,ist) = 0.0_JPRB
      else
          !-----------------------------------------------------------------------------------------
        if(transmission_aux %od_singlelayer(lay,ist,i)<min_od.OR.                  &
          & (tau_levm1 - tau_lev)<min_od)THEN

          rad_up_tl(lay,ist) = 0._JPRB
          rad_dwn_tl(lay,ist) = 0.0_JPRB
          if(lay == 1) then
            zup_tl(lay,ist,i) = 0._JPRB
            zdown_tl(lay,ist,i) = 0.0_JPRB
          endif
        else

      ! linear-in-tau calulation of the source function
          od_singlelayer_r=1.0_JPRB/transmission_aux % od_singlelayer(lay,ist,i)
          dtau_lay = tau_levm1 - tau_lev
          daux_lay = auxrad%air(lev,i)-auxrad%air(levm1,i)
          dtau_lay_tl = tau_levm1_tl - tau_lev_tl
          daux_lay_tl = rad_air_tl(lev,i)-rad_air_tl(levm1,i)
          B1_TL=rad_air_tl(levm1,i)*dtau_lay + auxrad%air(levm1,i)*dtau_lay_tl
          B2_TL=daux_lay_tl*tau_lev + tau_lev_tl*daux_lay

          od_singlelayer_r_tl = -transmission_aux_tl % od_singlelayer(lay,ist,i) * &
            & od_singlelayer_r**2

          B3_TL=daux_lay_tl*dtau_lay*od_singlelayer_r + &
            & daux_lay*dtau_lay_tl*od_singlelayer_r    + &
            & daux_lay*dtau_lay*od_singlelayer_r_tl

          rad_up_tl(lay,ist)   = (B1_TL-B2_TL+B3_TL)
          if(lay ==1) then
            zup_tl(lay,ist,i)   = rad_up_tl(lay,ist)
            rad_up_tl(lay,ist)   = 0._jprb
          endif

          If ( tau_lev > min_tau ) Then
            tau_lev_r=1.0_JPRB/tau_lev
            tau_lev_rm1=1.0_JPRB/tau_levm1
            tau_lev_r_tl = -tau_lev_tl * tau_lev_r**2
            tau_lev_rm1_tl = -tau_levm1_tl * tau_lev_rm1**2
            B1_2 = auxrad%air(levm1,i) * dtau_lay
            B2_2 = daux_lay * tau_lev
            B3_2 =                            &
              & daux_lay     * &
              & dtau_lay     * &
              & od_singlelayer_r
            rad_dwn_tl(lay,ist) =B1_TL*(tau_lev_rm1* &
              & tau_lev_r)                       - &
              & B3_TL*(tau_lev_rm1               * &
              & tau_lev_r)                       + &
              & B2_TL*(tau_lev_r**2)             + &
              & (B1_2-B3_2)                        * &
              & (tau_lev_rm1_tl             * &
              & tau_lev_r                        + &
              & tau_lev_r_tl                * &
              & tau_lev_rm1)                     + &
              & B2_2                               * &
              & tau_lev_r_tl                * &
              & 2._JPRB*tau_lev_r
          if(lay ==1) then
               zdown_tl(lay,ist,i)  = rad_dwn_tl(lay,ist)
               rad_dwn_tl(lay,ist) = 0.0_JPRB
             endif
          else
            rad_dwn_tl(lay,ist) = 0.0_JPRB
            if(lay == 1) zdown_tl(lay,ist,i)  =  0.0_JPRB
          End If

        endif
      endif

        !---Scattering of the solar beam----------------------------------------------------------

        if(opts%addaerosl.OR.opts%addclouds)then
          if(sun(i))then

          tausun_lev=transmission_aux % tausun_level(lev,ist,i)
          tausun_lev_tl=transmission_aux_tl % tausun_level(lev,ist,i)

          tausun_levm1=transmission_aux % tausun_level(levm1,ist,i)
          tausun_levm1_tl=transmission_aux_tl % tausun_level(levm1,ist,i)

            !----------------Upward single scattering of the solar beam-------------------------------

            fac1_2_tl=                               &
              & coef % ss_solar_spectrum(chan)                                      * &
              & transmission_scatt_ir_stream_tl%azphacup(ist,i,lay)*z4pi_r


            fac2_2_tl=                               &
              & transmission_scatt_ir_stream_tl%ssa(ist,i,lay)

            fac3_2_tl=                               &
              & (raytracing_tl%pathsat(lay,prof)*raytracing%pathsun(lay,prof)     - &
              & raytracing%pathsat(lay,prof)*raytracing_tl%pathsun(lay,prof))     / &
              & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

            fac4_2_tl=                               &
              & -transmission_aux_tl % odsun_singlelayer(lay,ist,i)               * &
              & exp(-transmission_aux % odsun_singlelayer(lay,ist,i))


            fac5_2_tl=                               &
              & -transmission_aux_tl % od_singlelayer(lay,ist,i)                  * &
              & exp(-transmission_aux % od_singlelayer(lay,ist,i))

            fac6_2_tl=                               &
              & coef % ss_solar_spectrum(chan)                                      * &
              & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lay)*z4pi_r

            rad_up_tl(lay,ist)    =   rad_up_tl(lay,ist)+                     &
              & fac1_2_tl                          *  &
              & auxrad_stream%fac2_2(lay,ist,i)                             * &
              & auxrad_stream%fac3_2(lay,ist,i)                             * &
              & (tausun_levm1 - tausun_lev)                                 + &
              & fac2_2_tl                          * &
              & auxrad_stream%fac1_2(lay,ist,i)                             * &
              & auxrad_stream%fac3_2(lay,ist,i)                             * &
              & (tausun_levm1 - tausun_lev)                                 + &
              & fac3_2_tl                            * &
              & auxrad_stream%fac1_2(lay,ist,i)                             * &
              & auxrad_stream%fac2_2(lay,ist,i)                             * &
              & (tausun_levm1 - tausun_lev)                                 + &
              & (tausun_levm1_tl - tausun_lev_tl)                           * &
              & auxrad_stream%fac1_2(lay,ist,i)                             * &
              & auxrad_stream%fac2_2(lay,ist,i)                             * &
              & auxrad_stream%fac3_2(lay,ist,i)

            !-------------------Downward single scattering of the solar beam--------------------------

            if(raytracing%pathsat(lay,prof) /=                                     &
              & raytracing%pathsun(lay,prof))then

              fac7_2_tl=                             &
                & (raytracing%pathsun(lay,prof)*raytracing_tl%pathsat(lay,prof)   - &
                & raytracing_tl%pathsun(lay,prof)*raytracing%pathsat(lay,prof))  / &
                & (raytracing%pathsun(lay,prof)-raytracing%pathsat(lay,prof))**2


            if(tau_lev>min_tau)then
              rad_dwn_tl(lay,ist)  = rad_dwn_tl(lay,ist)+                     &
                & fac6_2_tl                          * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac7_2(lay,ist,i)                           * &
                & (auxrad_stream%fac5_2(lay,ist,i)                          - &
                & auxrad_stream%fac4_2(lay,ist,i))                          * &
                & tausun_levm1                   / &
                & (tau_levm1 * tau_lev)                                     + &
                & fac2_2_tl                          * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac7_2(lay,ist,i)                           * &
                & (auxrad_stream%fac5_2(lay,ist,i)                          - &
                & auxrad_stream%fac4_2(lay,ist,i))                          * &
                & tausun_levm1                   / &
                & (tau_levm1 * tau_lev)                                     + &
                & fac7_2_tl                          * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & (auxrad_stream%fac5_2(lay,ist,i)                          - &
                & auxrad_stream%fac4_2(lay,ist,i))                          * &
                & tausun_levm1                   / &
                & (tau_levm1 * tau_lev)                                     + &
                & fac5_2_tl                          * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac7_2(lay,ist,i)                           * &
                & tausun_levm1                   / &
                & (tau_levm1 * tau_lev)                                     - &
                & fac4_2_tl                          * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac7_2(lay,ist,i)                           * &
                & tausun_levm1                   / &
                & (tau_levm1 * tau_lev)                                     + &
                & tausun_levm1_tl                * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac7_2(lay,ist,i)                           * &
                & (auxrad_stream%fac5_2(lay,ist,i)                          - &
                & auxrad_stream%fac4_2(lay,ist,i))                          / &
                & (tau_levm1 * tau_lev)                                     - &
                & tau_levm1_tl                  * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac7_2(lay,ist,i)                           * &
                & (auxrad_stream%fac5_2(lay,ist,i)                          - &
                & auxrad_stream%fac4_2(lay,ist,i))                          * &
                & tausun_levm1                   / &
                & (tau_levm1**2 * tau_lev)                                  - &
                & tau_lev_tl                       * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac7_2(lay,ist,i)                           * &
                & (auxrad_stream%fac5_2(lay,ist,i)                          - &
                & auxrad_stream%fac4_2(lay,ist,i))                          * &
                & tausun_levm1                   / &
                & (tau_levm1 * tau_lev**2)
            else
                rad_dwn_tl(lay,ist)=0._jprb
            endif
            else
            if(tau_lev>min_tau)then
              rad_dwn_tl(lay,ist)  =   rad_dwn_tl(lay,ist)                 + &
                & fac6_2_tl                          * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac4_2(lay,ist,i)                           * &
                & tausun_levm1                   * &
                & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
                & (tau_levm1 * tau_lev)                                     + &
                & fac2_2_tl                          * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac4_2(lay,ist,i)                           * &
                & tausun_levm1                   * &
                & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
                & (tau_levm1 * tau_lev)                                     + &
                & fac4_2_tl                          * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & tausun_levm1                   * &
                & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
                & (tau_levm1 * tau_lev)                                     + &
                & tausun_levm1_tl                  * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac4_2(lay,ist,i)                           * &
                & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
                & (tau_levm1 * tau_lev)                                     + &
                & transmission_aux_tl % odsun_singlelayer(lay,ist,i)              * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac4_2(lay,ist,i)                           * &
                & tausun_levm1                   / &
                & (tau_levm1 * tau_lev)                                     - &
                & tau_levm1_tl                     * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac4_2(lay,ist,i)                           * &
                & tausun_levm1                   * &
                & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
                & (tau_levm1**2 * tau_lev)                                  - &
                & tau_lev_tl                       * &
                & auxrad_stream%fac6_2(lay,ist,i)                           * &
                & auxrad_stream%fac2_2(lay,ist,i)                           * &
                & auxrad_stream%fac4_2(lay,ist,i)                           * &
                & tausun_levm1                   * &
                & transmission_aux % odsun_singlelayer(lay,ist,i)               / &
                & (tau_levm1 * tau_lev**2)
            else
                rad_dwn_tl(lay,ist)=0._jprb
            endif

            endif
          endif
        endif

      rad_up_tl_chan(i,lay,ist)=rad_up_tl(lay,ist)
      rad_dwn_tl_chan(i,lay,ist)=rad_dwn_tl(lay,ist)
    End Do
  End Do
End Do

ist=0
#ifdef RTTOV_ARCH_VECTOR
Do lay = 2, profiles(1) % nlayers
  !cdir nodep
  Do i=1,nchannels
#else
Do i=1,nchannels
  Do lay = 2, profiles(1) % nlayers
#endif
    zup_tl(lay,ist,i) =                                 &
      & zup_tl(lay-1,ist,i) + rad_up_tl_chan(i,lay,ist)
    zdown_tl(lay,ist,i) =                               &
      & zdown_tl(lay-1,ist,i) + rad_dwn_tl_chan(i,lay,ist)
    if(opts%addaerosl.OR.opts%addclouds)then
      if(sun(i))then
        if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
          zdown_tl(lay,ist,i)=0._jprb
        endif
      endif
    endif
  EndDo
end do

Do i=1,nchannels
  prof=chanprof(i)%prof
  Do ist=1,ircld%nstream(prof)
    Do lay = 2, profiles(1) % nlayers
      zup_tl(lay,ist,i) =                                 &
        & zup_tl(lay-1,ist,i) + rad_up_tl_chan(i,lay,ist)
      zdown_tl(lay,ist,i) =                               &
        & zdown_tl(lay-1,ist,i) + rad_dwn_tl_chan(i,lay,ist)
      if(opts%addaerosl.OR.opts%addclouds)then
        if(sun(i))then
          if(auxrad_stream%down_ref(ist,lay,i)<0._jprb)then
            zdown_tl(lay,ist,i)=0._jprb
          endif
        endif
      endif
    end do
  end do
EndDo

Do i=1,nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  lev = iv3lev(i)
  lay = iv3lay(i)
  !   aux     => aux_prof(    chanprof(i)%prof )
  !   aux_tl  => aux_prof_tl( chanprof(i)%prof )
  cfraction(i)       = aux_prof % s (chanprof(i)%prof)%cfraction
  cfraction_tl(i)    = aux_prof_tl % s (chanprof(i)%prof)%cfraction
EndDo

!---------------------------------------------------------------------------------------
!2.3 near-surface layer
!---------------------------------------------------------------------------------------
! add upward and downward parts
ist=0
!cdir nodep
Do i=1,nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  lev=iv3lev(i)
  lay=iv3lay(i)

  if(pfraction(i)<0)then
    lev1=iv3lev(i)
    lay1=lev1-1
  else
    lev1=iv3lev(i)+1
    lay1=lev1-1
  endif

  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
    if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.                          &
      & transmission_aux % tau_surf(ist,i)<0._JPRB)then

      meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%air(lev,i) ) * &
        & ( transmission_aux % tau_level(lev,ist,i)                                - &
        & transmission_aux % tau_surf(ist,i) )

      meanrad_up_tl = 0.5_JPRB *((( rad_surfair_tl(i)  + rad_air_tl(lev,i) )        * &
        & ( transmission_aux % tau_level(lev,ist,i)                                - &
        & transmission_aux % tau_surf(ist,i)         ))                            + &
        & (( auxrad%surfair(i)     + auxrad%air(lev,i)    )                        *  &
        & ( transmission_aux_tl % tau_level(lev,ist,i)                             - &
        & transmission_aux_tl % tau_surf(ist,i)      )))

      If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
        tau_prod = transmission_aux % tau_level(lev,ist,i)                          * &
          & transmission_aux % tau_surf(ist,i)
        rad_tmp = meanrad_up / ( transmission_aux % tau_level(lev,ist,i)         * &
          & transmission_aux % tau_surf(ist,i) )
        rad_tmp_tl = ( meanrad_up_tl                                               - &
          & meanrad_up * ( transmission_aux_tl % tau_level(lev,ist,i)              * &
          & transmission_aux % tau_surf(ist,i)                                     + &
          & transmission_aux % tau_level(lev,ist,i)                                * &
          & transmission_aux_tl % tau_surf(ist,i)) /tau_prod ) /tau_prod
      Else
        rad_tmp    = 0.0_JPRB
        rad_tmp_tl = 0.0_JPRB
      End If

      meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp
      meanrad_down_tl = zdown_tl(lay,ist,i) + rad_tmp_tl

      meanrad_up_tl = zup_tl(lay,ist,i) + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

    else
      if(transmission_aux%od_sfrac(ist,i)<min_od .OR.                                 &
        & ((transmission_aux % tau_level(lev,ist,i)                                 - &
        & transmission_aux % tau_surf(ist,i))<min_od))THEN

        rad_tmp = 0.0_JPRB
        meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp

        meanrad_up_tl     = 0.0_JPRB
        rad_tmp_tl= 0.0_JPRB

        meanrad_down_tl = zdown_tl(lay,ist,i) + rad_tmp_tl
        meanrad_up_tl   = zup_tl(lay,ist,i)   + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

      else
        ! compute linear in tau radiances
        B1_3=                       auxrad%air(lev,i)               * &
          & (transmission_aux % tau_level(lev,ist,i)  - &
          & transmission_aux % tau_surf(ist,i))

        B2_3=                             (auxrad%surfair(i)                - &
          & auxrad%air(lev,i))                        * &
          & transmission_aux % tau_surf(ist,i)

        B3_3=                             (auxrad%surfair(i)                - &
          & auxrad%air(lev,i))             * &
          & (transmission_aux % tau_level(lev,ist,i)                   - &
          & transmission_aux % tau_surf(ist,i))                       / &
          & (transmission_aux %od_sfrac (ist,i))



        B1_TL=rad_air_tl(lev,i)                                                     * &
          & (transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))                                      + &
          & transmission_aux_tl % tau_level(lev,ist,i)*auxrad%air(lev,i)           - &
          & transmission_aux_tl % tau_surf(ist,i)*auxrad%air(lev,i)

        B2_TL=rad_surfair_tl(i)*transmission_aux % tau_surf(ist,i)                  - &
          & rad_air_tl(lev,i)*transmission_aux % tau_surf(ist,i)                   + &
          & transmission_aux_tl % tau_surf(ist,i)                                    * &
          & (auxrad%surfair(i)-auxrad%air(lev,i))

        B3_TL=rad_surfair_tl(i)                                                       * &
          & (transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))                                      / &
          & (transmission_aux %od_sfrac (ist,i))                                     - &
          & rad_air_tl(lev,i)                                                        * &
          & (transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))                                      / &
          & (transmission_aux %od_sfrac (ist,i))                                     + &
          & transmission_aux_tl % tau_level(lev,ist,i)                               * &
          & (auxrad%surfair(i)-auxrad%air(lev,i))                                    / &
          & (transmission_aux %od_sfrac (ist,i))                                     - &
          & transmission_aux_tl % tau_surf(ist,i)                                    * &
          & (auxrad%surfair(i)-auxrad%air(lev,i))                                    / &
          & (transmission_aux %od_sfrac (ist,i))                                     - &
          & transmission_aux_tl %od_sfrac (ist,i)                                    * &
          & (auxrad%surfair(i)-auxrad%air(lev,i))                                    * &
          & (transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))                                      / &
          & (transmission_aux %od_sfrac (ist,i)**2)

        meanrad_up=B1_3-B2_3+B3_3

        meanrad_up_tl = B1_TL-B2_TL+B3_TL

        IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN

          rad_tmp= (B1_3-B3_3)                                       / &
            & (transmission_aux % tau_level(lev,ist,i)                    * &
            & transmission_aux % tau_surf(ist,i))                         + &
            & B2_3                                / &
            & (transmission_aux % tau_surf(ist,i))**2

          rad_tmp_tl=                                                              + &
            & B1_TL/(transmission_aux % tau_level(lev,ist,i)                          * &
            & transmission_aux % tau_surf(ist,i))                                     - &
            & B3_TL/(transmission_aux % tau_level(lev,ist,i)                          * &
            & transmission_aux % tau_surf(ist,i))                                     + &
            & B2_TL/(transmission_aux % tau_surf(ist,i))**2                           - &
            & transmission_aux_tl % tau_surf(ist,i)*2*B2_3 / &
            & (transmission_aux % tau_surf(ist,i))**3                                 - &
            & transmission_aux_tl % tau_level(lev,ist,i)                              * &
            & (B1_3-B3_3)         / &
            & (transmission_aux % tau_level(lev,ist,i)**2                             * &
            & transmission_aux % tau_surf(ist,i))                                     - &
            & transmission_aux_tl % tau_surf(ist,i)*(B1_3  - &
            & B3_3)                                          / &
            & (transmission_aux % tau_level(lev,ist,i)                                * &
            & transmission_aux % tau_surf(ist,i)**2)
        ELSE
          rad_tmp=0._JPRB
          rad_tmp_tl=0._JPRB
        ENDIF

        meanrad_down    = auxrad_stream%down(ist,lay,i)   + rad_tmp

        meanrad_down_tl = zdown_tl(lay,ist,i) + rad_tmp_tl
        meanrad_up_tl   = zup_tl(lay,ist,i)   + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

      Endif
    endif

    !---Scattering of the solar beam----------------------------------------------------------
    if(opts%addaerosl.or.opts%addclouds)then
      if(sun(i))then

        !--------------Upward single scattering of the solar beam---------------------------------

        fac1_3_tl=                                     &
          & coef % ss_solar_spectrum(chan)                                       * &
          & transmission_scatt_ir_stream_tl%azphacup(ist,i,lay)*z4pi_r

        fac2_3_tl=                                     &
          & transmission_scatt_ir_stream_tl%ssa(ist,i,lay)

        fac3_3_tl=                                     &
          & (raytracing_tl%pathsat(lay,prof)*raytracing%pathsun(lay,prof)      - &
          & raytracing%pathsat(lay,prof)*raytracing_tl%pathsun(lay,prof))      / &
          & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

        fac4_3_tl=                                     &
          & -transmission_aux_tl % odsun_sfrac(ist,i)                          * &
          & exp(-transmission_aux % odsun_sfrac(ist,i))

        fac5_3_tl=                                     &
          & -transmission_aux_tl % od_sfrac(ist,i)                             * &
          & exp(-transmission_aux % od_sfrac(ist,i))


        fac6_3_tl=                                     &
          & coef % ss_solar_spectrum(chan)                                 * &
          & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lay)*z4pi_r

        meanrad_up_tl   = meanrad_up_tl                                     + &
          & fac1_3_tl                                 * &
          & auxrad_stream%fac2_3(ist,i)                                  * &
          & auxrad_stream%fac3_3(ist,i)                                  * &
          & (transmission_aux % tausun_level(lev,ist,i)                      - &
          & transmission_aux % tausun_surf(ist,i))                           + &
          & fac2_3_tl                                 * &
          & auxrad_stream%fac1_3(ist,i)                                  * &
          & auxrad_stream%fac3_3(ist,i)                                  * &
          & (transmission_aux % tausun_level(lev,ist,i)                      - &
          & transmission_aux % tausun_surf(ist,i))                           + &
          & fac3_3_tl                                 * &
          & auxrad_stream%fac1_3(ist,i)                                  * &
          & auxrad_stream%fac2_3(ist,i)                                  * &
          & (transmission_aux % tausun_level(lev,ist,i)                      - &
          & transmission_aux % tausun_surf(ist,i))                           + &
          & (transmission_aux_tl % tausun_level(lev,ist,i)                     - &
          & transmission_aux_tl % tausun_surf(ist,i))                          * &
          & auxrad_stream%fac1_3(ist,i)                                  * &
          & auxrad_stream%fac2_3(ist,i)                                  * &
          & auxrad_stream%fac3_3(ist,i)
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

        !--------------Downward single scattering of the solar beam-------------------------------

        if(raytracing%pathsat(lay1,prof) /=                                     &
          & raytracing%pathsun(lay1,prof))then

          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
          meanrad_down=meanrad_down+auxrad_stream%fac6_3(ist,i)           * &
            & auxrad_stream%fac2_3(ist,i)                              * &
            & auxrad_stream%fac7_3(ist,i)                              * &
            & (auxrad_stream%fac5_3(ist,i)                             - &
            & auxrad_stream%fac4_3(ist,i))                             * &
            & transmission_aux %tausun_level(lev,ist,i)                    / &
            & (transmission_aux %tau_level(lev,ist,i)                      * &
            & transmission_aux %tau_surf(ist,i))
          endif
          meanrad_down_ref=meanrad_down

          if(meanrad_down<0._jprb)then
            meanrad_down=0._jprb
          endif

          fac7_3_tl=                                   &
            & (raytracing%pathsun(lay1,prof)*raytracing_tl%pathsat(lay1,prof) - &
            & raytracing_tl%pathsun(lay1,prof)*raytracing%pathsat(lay1,prof))/ &
            & (raytracing%pathsun(lay1,prof)-raytracing%pathsat(lay1,prof))**2

          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
          meanrad_down_tl=meanrad_down_tl                                     + &
            & fac6_3_tl                              * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac7_3(ist,i)                               * &
            & (auxrad_stream%fac5_3(ist,i)                              - &
            & auxrad_stream%fac4_3(ist,i))                              * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & fac2_3_tl                              * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac7_3(ist,i)                               * &
            & (auxrad_stream%fac5_3(ist,i)                              - &
            & auxrad_stream%fac4_3(ist,i))                              * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & fac7_3_tl                              * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & (auxrad_stream%fac5_3(ist,i)                              - &
            & auxrad_stream%fac4_3(ist,i))                              * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & fac5_3_tl                              * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac7_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            - &
            & fac4_3_tl                              * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac7_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & transmission_aux_tl %tausun_level(lev,ist,i)                    * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac7_3(ist,i)                               * &
            & (auxrad_stream%fac5_3(ist,i)                              - &
            & auxrad_stream%fac4_3(ist,i))                              / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            - &
            & transmission_aux_tl %tau_level(lev,ist,i)                       * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac7_3(ist,i)                               * &
            & (auxrad_stream%fac5_3(ist,i)                              - &
            & auxrad_stream%fac4_3(ist,i))                              * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)**2                    * &
            & transmission_aux %tau_surf(ist,i))                            - &
            & transmission_aux_tl %tau_surf(ist,i)                            * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac7_3(ist,i)                               * &
            & (auxrad_stream%fac5_3(ist,i)                              - &
            & auxrad_stream%fac4_3(ist,i))                              * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i)**2)
          endif
          if(meanrad_down_ref<0._jprb)then
            meanrad_down_tl=0._jprb
          endif

        else
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
          meanrad_down=meanrad_down+  auxrad_stream%fac6_3(ist,i)         * &
            & auxrad_stream%fac2_3(ist,i)                              * &
            & auxrad_stream%fac4_3(ist,i)                              * &
            & transmission_aux %tausun_level(lev,ist,i)                    * &
            & transmission_aux % odsun_sfrac(ist,i)                        / &
            & (transmission_aux %tau_level(lev,ist,i)                      * &
            & transmission_aux %tau_surf(ist,i))
            endif
          meanrad_down_ref=meanrad_down

          if(meanrad_down<0._jprb)then
            meanrad_down=0._jprb
          endif

          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
          meanrad_down_tl=meanrad_down_tl                                   + &
            & fac6_3_tl                              * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac4_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     * &
            & transmission_aux % odsun_sfrac(ist,i)                         / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & fac2_3_tl                              * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac4_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     * &
            & transmission_aux % odsun_sfrac(ist,i)                         / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & fac4_3_tl                              * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     * &
            & transmission_aux % odsun_sfrac(ist,i)                         / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & transmission_aux_tl %tausun_level(lev,ist,i)                    * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac4_3(ist,i)                               * &
            & transmission_aux % odsun_sfrac(ist,i)                         / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            + &
            & transmission_aux_tl % odsun_sfrac(ist,i)                        * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac4_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i))                            - &
            & transmission_aux_tl %tau_level(lev,ist,i)                       * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac4_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     * &
            & transmission_aux % odsun_sfrac(ist,i)                         / &
            & (transmission_aux %tau_level(lev,ist,i)**2                    * &
            & transmission_aux %tau_surf(ist,i))                            - &
            & transmission_aux_tl %tau_surf(ist,i)                            * &
            & auxrad_stream%fac6_3(ist,i)                               * &
            & auxrad_stream%fac2_3(ist,i)                               * &
            & auxrad_stream%fac4_3(ist,i)                               * &
            & transmission_aux %tausun_level(lev,ist,i)                     * &
            & transmission_aux % odsun_sfrac(ist,i)                         / &
            & (transmission_aux %tau_level(lev,ist,i)                       * &
            & transmission_aux %tau_surf(ist,i)**2)
          endif
          if(meanrad_down_ref<0._jprb)then
            meanrad_down_tl=0._jprb
          endif
        endif

      endif
    endif

  if(ist==0)then
    rad_tl % clear(i) =                                                            &
      & meanrad_up_tl                                                             + &
      & transmission_aux % tau_surf(ist,i) * ( reflectivity(i)                    * &
      & ( meanrad_down_tl * transmission_aux % tau_surf(ist,i)                    + &
      & 2._JPRB * transmission_aux_tl % tau_surf(ist,i) * meanrad_down )          + &
      & reflectivity_tl(i) * meanrad_down *  transmission_aux % tau_surf(ist,i))

    ! clear sky radiance without reflection term
    ! without surface contribution at this line

    rad_tl % upclear(i) = meanrad_up_tl

    ! reflected clear sky downwelling radiance

    rad_tl % reflclear(i) =  transmission_aux % tau_surf(ist,i)                  * &
      & ( reflectivity(i) * ( meanrad_down_tl * transmission_aux % tau_surf(ist,i)+ &
      & 2.0_JPRB * transmission_aux_tl % tau_surf(ist,i) * meanrad_down )         + &
      & reflectivity_tl(i) * meanrad_down *  transmission_aux % tau_surf(ist,i))

  else
    auxrad_stream_tl%cloudy(ist,i)=                                            &
      & meanrad_up_tl                                                               + &
      & transmission_aux % tau_surf(ist,i) * ( reflectivity(i)                    * &
      & ( meanrad_down_tl * transmission_aux % tau_surf(ist,i)                    + &
      & 2._JPRB * transmission_aux_tl % tau_surf(ist,i) * meanrad_down )          + &
      & reflectivity_tl(i) * meanrad_down *  transmission_aux % tau_surf(ist,i))
  endif

  zup_tl(iv2lay(i),ist,i) = meanrad_up_tl
End Do
Do i=1,nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  lev=iv3lev(i)
  lay=iv3lay(i)
  if(pfraction(i)<0)then
    lev1=iv3lev(i)
    lay1=lev1-1
  else
    lev1=iv3lev(i)+1
    lay1=lev1-1
  endif

  If(coef % id_sensor == sensor_id_po)Then
    pol_id = coef % fastem_polar(chan) + 1_jpim
  Else
    pol_id = 0_jpim
  Endif
  do ist=1,ircld%nstream(prof)

      if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.                          &
        & transmission_aux % tau_surf(ist,i)<0._JPRB)then

        meanrad_up = 0.5_JPRB * ( auxrad%surfair(i) + auxrad%air(lev,i) ) * &
          & ( transmission_aux % tau_level(lev,ist,i)                                - &
          & transmission_aux % tau_surf(ist,i) )

        meanrad_up_tl = 0.5_JPRB *((( rad_surfair_tl(i)  + rad_air_tl(lev,i) )        * &
          & ( transmission_aux % tau_level(lev,ist,i)                                - &
          & transmission_aux % tau_surf(ist,i)         ))                            + &
          & (( auxrad%surfair(i)     + auxrad%air(lev,i)    )                        *  &
          & ( transmission_aux_tl % tau_level(lev,ist,i)                             - &
          & transmission_aux_tl % tau_surf(ist,i)      )))

        If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
          tau_prod = transmission_aux % tau_level(lev,ist,i)                          * &
            & transmission_aux % tau_surf(ist,i)
          rad_tmp = meanrad_up / ( transmission_aux % tau_level(lev,ist,i)         * &
            & transmission_aux % tau_surf(ist,i) )
          rad_tmp_tl = ( meanrad_up_tl                                               - &
            & meanrad_up * ( transmission_aux_tl % tau_level(lev,ist,i)              * &
            & transmission_aux % tau_surf(ist,i)                                     + &
            & transmission_aux % tau_level(lev,ist,i)                                * &
            & transmission_aux_tl % tau_surf(ist,i)) /tau_prod ) /tau_prod
        Else
          rad_tmp    = 0.0_JPRB
          rad_tmp_tl = 0.0_JPRB
        End If

        meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp
        meanrad_down_tl = zdown_tl(lay,ist,i) + rad_tmp_tl

        meanrad_up_tl = zup_tl(lay,ist,i) + meanrad_up_tl

      else
        if(transmission_aux%od_sfrac(ist,i)<min_od .OR.                                 &
          & ((transmission_aux % tau_level(lev,ist,i)                                 - &
          & transmission_aux % tau_surf(ist,i))<min_od))THEN

          rad_tmp = 0.0_JPRB
          meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp

          meanrad_up_tl     = 0.0_JPRB
          rad_tmp_tl= 0.0_JPRB

          meanrad_down_tl = zdown_tl(lay,ist,i) + rad_tmp_tl
          meanrad_up_tl   = zup_tl(lay,ist,i)   + meanrad_up_tl

        else
          B1_3=                       auxrad%air(lev,i)               * &
            & (transmission_aux % tau_level(lev,ist,i)  - &
            & transmission_aux % tau_surf(ist,i))

          B2_3=                             (auxrad%surfair(i)                - &
            & auxrad%air(lev,i))                        * &
            & transmission_aux % tau_surf(ist,i)

          B3_3=                             (auxrad%surfair(i)                - &
            & auxrad%air(lev,i))             * &
            & (transmission_aux % tau_level(lev,ist,i)                   - &
            & transmission_aux % tau_surf(ist,i))                       / &
            & (transmission_aux %od_sfrac (ist,i))



          B1_TL=rad_air_tl(lev,i)                                                     * &
            & (transmission_aux % tau_level(lev,ist,i)                                 - &
            & transmission_aux % tau_surf(ist,i))                                      + &
            & transmission_aux_tl % tau_level(lev,ist,i)*auxrad%air(lev,i)           - &
            & transmission_aux_tl % tau_surf(ist,i)*auxrad%air(lev,i)

          B2_TL=rad_surfair_tl(i)*transmission_aux % tau_surf(ist,i)                  - &
            & rad_air_tl(lev,i)*transmission_aux % tau_surf(ist,i)                   + &
            & transmission_aux_tl % tau_surf(ist,i)                                    * &
            & (auxrad%surfair(i)-auxrad%air(lev,i))

          B3_TL=rad_surfair_tl(i)                                                       * &
            & (transmission_aux % tau_level(lev,ist,i)                                 - &
            & transmission_aux % tau_surf(ist,i))                                      / &
            & (transmission_aux %od_sfrac (ist,i))                                     - &
            & rad_air_tl(lev,i)                                                        * &
            & (transmission_aux % tau_level(lev,ist,i)                                 - &
            & transmission_aux % tau_surf(ist,i))                                      / &
            & (transmission_aux %od_sfrac (ist,i))                                     + &
            & transmission_aux_tl % tau_level(lev,ist,i)                               * &
            & (auxrad%surfair(i)-auxrad%air(lev,i))                                    / &
            & (transmission_aux %od_sfrac (ist,i))                                     - &
            & transmission_aux_tl % tau_surf(ist,i)                                    * &
            & (auxrad%surfair(i)-auxrad%air(lev,i))                                    / &
            & (transmission_aux %od_sfrac (ist,i))                                     - &
            & transmission_aux_tl %od_sfrac (ist,i)                                    * &
            & (auxrad%surfair(i)-auxrad%air(lev,i))                                    * &
            & (transmission_aux % tau_level(lev,ist,i)                                 - &
            & transmission_aux % tau_surf(ist,i))                                      / &
            & (transmission_aux %od_sfrac (ist,i)**2)

          meanrad_up=B1_3-B2_3+B3_3

          meanrad_up_tl = B1_TL-B2_TL+B3_TL

          IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN

            rad_tmp= (B1_3-B3_3)                                       / &
              & (transmission_aux % tau_level(lev,ist,i)                    * &
              & transmission_aux % tau_surf(ist,i))                         + &
              & B2_3                                / &
              & (transmission_aux % tau_surf(ist,i))**2

            rad_tmp_tl=                                                              + &
              & B1_TL/(transmission_aux % tau_level(lev,ist,i)                          * &
              & transmission_aux % tau_surf(ist,i))                                     - &
              & B3_TL/(transmission_aux % tau_level(lev,ist,i)                          * &
              & transmission_aux % tau_surf(ist,i))                                     + &
              & B2_TL/(transmission_aux % tau_surf(ist,i))**2                           - &
              & transmission_aux_tl % tau_surf(ist,i)*2*B2_3 / &
              & (transmission_aux % tau_surf(ist,i))**3                                 - &
              & transmission_aux_tl % tau_level(lev,ist,i)                              * &
              & (B1_3-B3_3)         / &
              & (transmission_aux % tau_level(lev,ist,i)**2                             * &
              & transmission_aux % tau_surf(ist,i))                                     - &
              & transmission_aux_tl % tau_surf(ist,i)*(B1_3  - &
              & B3_3)                                          / &
              & (transmission_aux % tau_level(lev,ist,i)                                * &
              & transmission_aux % tau_surf(ist,i)**2)
          ELSE
            rad_tmp=0._JPRB
            rad_tmp_tl=0._JPRB
          ENDIF

          meanrad_down    = auxrad_stream%down(ist,lay,i)   + rad_tmp

          meanrad_down_tl = zdown_tl(lay,ist,i) + rad_tmp_tl
          meanrad_up_tl   = zup_tl(lay,ist,i)   + meanrad_up_tl
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up_tl = 0.0_jprb

        Endif
      endif

      !---Scattering of the solar beam----------------------------------------------------------
      if(opts%addaerosl.or.opts%addclouds)then
        if(sun(i))then

          !--------------Upward single scattering of the solar beam---------------------------------

          fac1_3_tl=                                     &
            & coef % ss_solar_spectrum(chan)                                       * &
            & transmission_scatt_ir_stream_tl%azphacup(ist,i,lay)*z4pi_r

          fac2_3_tl=                                     &
            & transmission_scatt_ir_stream_tl%ssa(ist,i,lay)

          fac3_3_tl=                                     &
            & (raytracing_tl%pathsat(lay,prof)*raytracing%pathsun(lay,prof)      - &
            & raytracing%pathsat(lay,prof)*raytracing_tl%pathsun(lay,prof))      / &
            & (raytracing%pathsat(lay,prof)+raytracing%pathsun(lay,prof))**2

          fac4_3_tl=                                     &
            & -transmission_aux_tl % odsun_sfrac(ist,i)                          * &
            & exp(-transmission_aux % odsun_sfrac(ist,i))

          fac5_3_tl=                                     &
            & -transmission_aux_tl % od_sfrac(ist,i)                             * &
            & exp(-transmission_aux % od_sfrac(ist,i))


          fac6_3_tl=                                     &
            & coef % ss_solar_spectrum(chan)                                 * &
            & transmission_scatt_ir_stream_tl%azphacdo(ist,i,lay)*z4pi_r

          meanrad_up_tl   = meanrad_up_tl                                     + &
            & fac1_3_tl                                 * &
            & auxrad_stream%fac2_3(ist,i)                                  * &
            & auxrad_stream%fac3_3(ist,i)                                  * &
            & (transmission_aux % tausun_level(lev,ist,i)                      - &
            & transmission_aux % tausun_surf(ist,i))                           + &
            & fac2_3_tl                                 * &
            & auxrad_stream%fac1_3(ist,i)                                  * &
            & auxrad_stream%fac3_3(ist,i)                                  * &
            & (transmission_aux % tausun_level(lev,ist,i)                      - &
            & transmission_aux % tausun_surf(ist,i))                           + &
            & fac3_3_tl                                 * &
            & auxrad_stream%fac1_3(ist,i)                                  * &
            & auxrad_stream%fac2_3(ist,i)                                  * &
            & (transmission_aux % tausun_level(lev,ist,i)                      - &
            & transmission_aux % tausun_surf(ist,i))                           + &
            & (transmission_aux_tl % tausun_level(lev,ist,i)                     - &
            & transmission_aux_tl % tausun_surf(ist,i))                          * &
            & auxrad_stream%fac1_3(ist,i)                                  * &
            & auxrad_stream%fac2_3(ist,i)                                  * &
            & auxrad_stream%fac3_3(ist,i)

          !--------------Downward single scattering of the solar beam-------------------------------

          if(raytracing%pathsat(lay1,prof) /=                                     &
            & raytracing%pathsun(lay1,prof))then

            if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+auxrad_stream%fac6_3(ist,i)           * &
              & auxrad_stream%fac2_3(ist,i)                              * &
              & auxrad_stream%fac7_3(ist,i)                              * &
              & (auxrad_stream%fac5_3(ist,i)                             - &
              & auxrad_stream%fac4_3(ist,i))                             * &
              & transmission_aux %tausun_level(lev,ist,i)                    / &
              & (transmission_aux %tau_level(lev,ist,i)                      * &
              & transmission_aux %tau_surf(ist,i))
            endif
            meanrad_down_ref=meanrad_down

            if(meanrad_down<0._jprb)then
              meanrad_down=0._jprb
            endif

            fac7_3_tl=                                   &
              & (raytracing%pathsun(lay1,prof)*raytracing_tl%pathsat(lay1,prof) - &
              & raytracing_tl%pathsun(lay1,prof)*raytracing%pathsat(lay1,prof))/ &
              & (raytracing%pathsun(lay1,prof)-raytracing%pathsat(lay1,prof))**2

            if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down_tl=meanrad_down_tl                                     + &
              & fac6_3_tl                              * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac7_3(ist,i)                               * &
              & (auxrad_stream%fac5_3(ist,i)                              - &
              & auxrad_stream%fac4_3(ist,i))                              * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & fac2_3_tl                              * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac7_3(ist,i)                               * &
              & (auxrad_stream%fac5_3(ist,i)                              - &
              & auxrad_stream%fac4_3(ist,i))                              * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & fac7_3_tl                              * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & (auxrad_stream%fac5_3(ist,i)                              - &
              & auxrad_stream%fac4_3(ist,i))                              * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & fac5_3_tl                              * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac7_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            - &
              & fac4_3_tl                              * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac7_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & transmission_aux_tl %tausun_level(lev,ist,i)                    * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac7_3(ist,i)                               * &
              & (auxrad_stream%fac5_3(ist,i)                              - &
              & auxrad_stream%fac4_3(ist,i))                              / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            - &
              & transmission_aux_tl %tau_level(lev,ist,i)                       * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac7_3(ist,i)                               * &
              & (auxrad_stream%fac5_3(ist,i)                              - &
              & auxrad_stream%fac4_3(ist,i))                              * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)**2                    * &
              & transmission_aux %tau_surf(ist,i))                            - &
              & transmission_aux_tl %tau_surf(ist,i)                            * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac7_3(ist,i)                               * &
              & (auxrad_stream%fac5_3(ist,i)                              - &
              & auxrad_stream%fac4_3(ist,i))                              * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i)**2)
            endif
            if(meanrad_down_ref<0._jprb)then
              meanrad_down_tl=0._jprb
            endif

          else

            if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+  auxrad_stream%fac6_3(ist,i)         * &
              & auxrad_stream%fac2_3(ist,i)                              * &
              & auxrad_stream%fac4_3(ist,i)                              * &
              & transmission_aux %tausun_level(lev,ist,i)                    * &
              & transmission_aux % odsun_sfrac(ist,i)                        / &
              & (transmission_aux %tau_level(lev,ist,i)                      * &
              & transmission_aux %tau_surf(ist,i))
              endif
            meanrad_down_ref=meanrad_down

            if(meanrad_down<0._jprb)then
              meanrad_down=0._jprb
            endif

            if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down_tl=meanrad_down_tl                                   + &
              & fac6_3_tl                              * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac4_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     * &
              & transmission_aux % odsun_sfrac(ist,i)                         / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & fac2_3_tl                              * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac4_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     * &
              & transmission_aux % odsun_sfrac(ist,i)                         / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & fac4_3_tl                              * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     * &
              & transmission_aux % odsun_sfrac(ist,i)                         / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & transmission_aux_tl %tausun_level(lev,ist,i)                    * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac4_3(ist,i)                               * &
              & transmission_aux % odsun_sfrac(ist,i)                         / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            + &
              & transmission_aux_tl % odsun_sfrac(ist,i)                        * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac4_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i))                            - &
              & transmission_aux_tl %tau_level(lev,ist,i)                       * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac4_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     * &
              & transmission_aux % odsun_sfrac(ist,i)                         / &
              & (transmission_aux %tau_level(lev,ist,i)**2                    * &
              & transmission_aux %tau_surf(ist,i))                            - &
              & transmission_aux_tl %tau_surf(ist,i)                            * &
              & auxrad_stream%fac6_3(ist,i)                               * &
              & auxrad_stream%fac2_3(ist,i)                               * &
              & auxrad_stream%fac4_3(ist,i)                               * &
              & transmission_aux %tausun_level(lev,ist,i)                     * &
              & transmission_aux % odsun_sfrac(ist,i)                         / &
              & (transmission_aux %tau_level(lev,ist,i)                       * &
              & transmission_aux %tau_surf(ist,i)**2)
            endif
            if(meanrad_down_ref<0._jprb)then
              meanrad_down_tl=0._jprb
            endif
          endif

        endif
      endif

    if(ist==0)then

      rad_tl % clear(i) =                                                              &
        & meanrad_up_tl                                                               + &
        & transmission_aux % tau_surf(ist,i) * ( reflectivity(i)                    * &
        & ( meanrad_down_tl * transmission_aux % tau_surf(ist,i)                    + &
        & 2._JPRB * transmission_aux_tl % tau_surf(ist,i) * meanrad_down )          + &
        & reflectivity_tl(i) * meanrad_down *  transmission_aux % tau_surf(ist,i))

      ! clear sky radiance without reflection term
      ! without surface contribution at this line

      rad_tl % upclear(i) = meanrad_up_tl

      ! reflected clear sky downwelling radiance

      rad_tl % reflclear(i) =  transmission_aux % tau_surf(ist,i)                  * &
        & ( reflectivity(i) * ( meanrad_down_tl * transmission_aux % tau_surf(ist,i)+ &
        & 2.0_JPRB * transmission_aux_tl % tau_surf(ist,i) * meanrad_down )         + &
        & reflectivity_tl(i) * meanrad_down *  transmission_aux % tau_surf(ist,i))

    else
      auxrad_stream_tl%cloudy(ist,i)=                                            &
        & meanrad_up_tl                                                               + &
        & transmission_aux % tau_surf(ist,i) * ( reflectivity(i)                    * &
        & ( meanrad_down_tl * transmission_aux % tau_surf(ist,i)                    + &
        & 2._JPRB * transmission_aux_tl % tau_surf(ist,i) * meanrad_down )          + &
        & reflectivity_tl(i) * meanrad_down *  transmission_aux % tau_surf(ist,i))
    endif

    zup_tl(iv2lay(i),ist,i) = meanrad_up_tl
  Enddo
End Do

!-----------------------
!3. surface contribution
!-----------------------

ist=0
!cdir nodep
Do i = 1, nchannels
  prof=chanprof(i)%prof
  rad_tl % clear(i) =                                                              &
    & rad_tl % clear(i)                                                              + &
    & auxrad%skin(i) * (emissivity_tl(i) * transmission_aux % tau_surf(ist,i)      + &
    & emissivity(i) * transmission_aux_tl % tau_surf(ist,i))                       + &
    & rad_skin_tl(i) * emissivity(i) * transmission_aux % tau_surf(ist,i)
End Do
Do i = 1, nchannels
  prof=chanprof(i)%prof
  do ist=1,ircld%nstream(prof)
    auxrad_stream_tl%cloudy(ist,i)=auxrad_stream_tl%cloudy(ist,i)      + &
      & emissivity_tl(i) * transmission_aux % tau_surf(ist,i) * auxrad%skin(i)       + &
      & transmission_aux_tl % tau_surf(ist,i)*emissivity(i) * auxrad%skin(i)         + &
      & rad_skin_tl(i) *emissivity(i) *transmission_aux % tau_surf(ist,i)
  End Do
End Do


! clear sky radiance without reflection term

!cdir nodep
Do i = 1, nchannels
  prof=chanprof(i)%prof
  rad_tl % upclear(i)                                                                = &
    & rad_tl % upclear(i)                                                              + &
    & auxrad%skin(i) * (emissivity_tl(i) * transmission_aux % tau_surf(0,i)        + &
    & emissivity(i) * transmission_aux_tl % tau_surf(0,i))                         + &
    & rad_skin_tl(i) * emissivity(i) * transmission_aux % tau_surf(0,i)

Enddo

!--------------------------------
!4. solar contribution
!--------------------------------

if(coef%fmv_model_ver == 9)then
  ist=0
  !cdir nodep
  Do i=1,nchannels
    prof=chanprof(i)%prof
    chan=chanprof(i)%chan
    if(sun(i))then
      if(profiles(prof)%skin%surftype==surftype_sea)then
        if(sunglint % s (prof)%windsp==0)then
          rad_tl % clear(i)=rad_tl % clear(i)+coef%ss_solar_spectrum(chan) * &
            & sunglint_tl % s (prof)%glint*transmission_aux % tausun_surf(ist,i)* &
            & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r   + &
            & coef % ss_solar_spectrum(chan) *sunglint % s (prof)%glint           * &
            & transmission_aux_tl % tausun_surf(ist,i)*fresnrefl(i)     * &
            & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
            & coef % ss_solar_spectrum(chan) *sunglint % s (prof)%glint           * &
            & transmission_aux % tausun_surf(ist,i)*fresnrefl_tl(i)     * &
            & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

        else
          rad_tl % clear(i) =rad_tl%clear(i)+coef%ss_solar_spectrum(chan)  * &
            & sunglint_tl % s (prof)%glint*transmission_aux % tausun_surf(ist,i)* &
            & fresnrefl(i)                                                + &
            & coef % ss_solar_spectrum(chan)*sunglint % s (prof)%glint            * &
            & transmission_aux_tl % tausun_surf(ist,i)*fresnrefl(i)     + &
            & coef % ss_solar_spectrum(chan)*sunglint % s (prof)%glint            * &
            & transmission_aux % tausun_surf(ist,i)*fresnrefl_tl(i)
        endif
      else if (profiles(prof)%skin%surftype==surftype_land)then
        rad_tl % clear(i)   = rad_tl % clear(i) + reflectivity_tl(i)       * &
          & transmission_aux%tausun_surf(ist,i)                          * &
          & coef%ss_solar_spectrum(chan)                                   * &
          & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
          & reflectivity(i)*transmission_aux_tl % tausun_surf(ist,i)     * &
          & coef % ss_solar_spectrum(chan)                                 * &
          & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
      endif
    endif
  enddo
  Do i=1,nchannels
    prof=chanprof(i)%prof
    chan=chanprof(i)%chan
    do ist=1,ircld%nstream(prof)
      if(sun(i))then
        if(profiles(prof)%skin%surftype==surftype_sea)then
          if(sunglint % s (prof)%windsp==0)then
            auxrad_stream_tl%cloudy(ist,i)=                              &
              & auxrad_stream_tl%cloudy(ist,i)         +  &
              & coef % ss_solar_spectrum(chan) * &
              & sunglint_tl % s (prof)%glint*transmission_aux % tausun_surf(ist,i)* &
              & fresnrefl(i)*cos(profiles(prof)%sunzenangle*deg2rad)*pi_r   + &
              & coef % ss_solar_spectrum(chan) *sunglint % s (prof)%glint           * &
              & transmission_aux_tl % tausun_surf(ist,i)*fresnrefl(i)     * &
              & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
              & coef % ss_solar_spectrum(chan) *sunglint % s (prof)%glint           * &
              & transmission_aux % tausun_surf(ist,i)*fresnrefl_tl(i)     * &
              & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r

          else
            auxrad_stream_tl%cloudy(ist,i)=                              &
              & auxrad_stream_tl%cloudy(ist,i)              + &
              & coef % ss_solar_spectrum(chan)                                 * &
              & sunglint_tl % s (prof)%glint*transmission_aux % tausun_surf(ist,i)* &
              & fresnrefl(i)                                                + &
              & coef % ss_solar_spectrum(chan)*sunglint % s (prof)%glint            * &
              & transmission_aux_tl % tausun_surf(ist,i)*fresnrefl(i)     + &
              & coef % ss_solar_spectrum(chan)*sunglint % s (prof)%glint            * &
              & transmission_aux % tausun_surf(ist,i)*fresnrefl_tl(i)
          endif
        else if (profiles(prof)%skin%surftype==surftype_land)then
          auxrad_stream_tl%cloudy(ist,i)=                                &
            & auxrad_stream_tl%cloudy(ist,i)            + &
            & reflectivity_tl(i)                                             * &
            & transmission_aux % tausun_surf(ist,i)                        * &
            & coef % ss_solar_spectrum(chan)                                 * &
            & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r                   + &
            & reflectivity(i)*transmission_aux_tl % tausun_surf(ist,i)     * &
            & coef % ss_solar_spectrum(chan)                                 * &
            & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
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
    prof=chanprof(i)%prof
    do ist=0,ircld%nstream(prof)
      if(ist==0)then
        rad_tl % clear(i)                                                            = &
          & rad_tl % clear(i) + &
          & reflectivity_tl(i) * auxrad%cosmic(i) * transmission_aux % tau_surf(ist,i)* &
          & transmission_aux % tau_surf(ist,i)                                        + &
          & 2 * reflectivity(i)*auxrad%cosmic(i)*transmission_aux_tl % tau_surf(ist,i)* &
          & transmission_aux % tau_surf(ist,i)
      else
        auxrad_stream_tl%cloudy(ist,i)=auxrad_stream_tl%cloudy(ist,i)    + &
          & reflectivity_tl(i) * auxrad%cosmic(i) * transmission_aux % tau_surf(ist,i)* &
          & transmission_aux % tau_surf(ist,i)                                        + &
          & 2 * reflectivity(i)*auxrad%cosmic(i)*transmission_aux_tl % tau_surf(ist,i)* &
          & transmission_aux % tau_surf(ist,i)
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
! explicit loop over layers now - exclude rad_air_tl (0,0,:), go from (1,0,:)

!rad_tl % overcast(:,:) = &
! & zup_tl(:,0,:) +&
! & rad_layer_tl(:,:) * transmission % tau_layer(:,0,:) +&
! & auxrad%layer(:,:)    * transmission_tl % tau_layer(:,0,:)

do i=1,nchannels
  do lay=1,profiles(1)%nlayers
    lev = lay+1
    rad_tl % overcast(lay,i) = &
      & zup_tl(lay,0,i) +               &
      & rad_air_tl(lev,i) * transmission_aux % tau_level(lev,0,i) +&
      & auxrad%air(lev,i) * transmission_aux_tl % tau_level(lev,0,i)
  enddo
enddo
Do i = 1, nchannels
  lay = iv2lay(i)
  rad_tl % overcast(lay,i) =  zup_tl(lay,0,i)             +&
    & transmission_aux_tl % tau_surf(0,i) * auxrad%surfair(i) +&
    & transmission_aux % tau_surf(0,i)    * rad_surfair_tl(i)
  !--------------------------------------------
  !6.2 Interpolate to given cloud-top pressures
  !--------------------------------------------
  lay  = aux_prof % s (chanprof(i)%prof)% nearestlev_ctp-1
  p1   = aux_prof % s (chanprof(i)%prof)% pfraction_ctp
  p2   = aux_prof_tl % s (chanprof(i)%prof)% pfraction_ctp

  rad_tl % cloudy(i) =&
    & rad_tl%overcast(lay,i)    +&
    & (rad_tl%overcast(lay-1,i) - rad_tl%overcast(lay,i)) * p1 +&
    & (rad%overcast(lay-1,i)    - rad%overcast(lay,i))    * p2

End Do

!-----------------------------------
! 7. Calculate complex cloudy radiances
!-----------------------------------
If(opts%addaerosl.OR.opts%addclouds)then
  rad_tl % cloudy=0.
  Do i = 1, nchannels
    prof=chanprof(i)%prof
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
    prof=chanprof(i)%prof
    rad_tl % cloudy(i)=rad_tl % cloudy(i)+rad_tl % clear(i)*ircld%XSTRCLR(prof)  + &
      & ircld_tl%XSTRCLR(prof) *rad % clear(i)
  End do
Endif
!---------------------------
!8. calculate total radiance
!---------------------------

If(opts%addaerosl.OR.opts%addclouds)then
  rad_tl % total(:) = rad_tl % cloudy(:)
Else
  if(.not.opts%addpc)then
    rad_tl % total(:) = &
      & rad_tl % clear(:) +&
      & cfraction(:)    * ( rad_tl%cloudy(:) - rad_tl%clear(:) ) +&
      & cfraction_tl(:) * ( rad%cloudy(:)    - rad%clear(:) )
   else
     rad_tl % total(:) = rad_tl % clear(:)
   endif
Endif

!-----------------------------------------------
!9. convert radiances to brightness temperatures
!-----------------------------------------------

Call rttov_calcbt_tl( &
  & chanprof,      &! in
  & coef,          &! in
  & rad,           &! in
  & rad_tl     )    ! inout
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE_TL',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_integrate_tl
