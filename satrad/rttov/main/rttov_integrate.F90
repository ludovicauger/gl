!OPTION! -O nomove
Subroutine rttov_integrate( &
  & addcosmic,     &! in
  & opts,          &
  & nstreams ,     &! in
  & chanprof,      &! in
  & emissivity,    &! in
  & reflectivity,  &! in
  & fresnrefl,     &! in
  & sunglint,      &! in
  & sun,           &! in
  & transmission_aux,  &! in
  & transmission_scatt_ir_stream,&
  & profiles,      &! in
  & aux_prof,      &! in
  & coef,          &! in
  & raytracing  ,  &! in
  & ircld,         &! in
  & rad,           &! inout
  & auxrad,        &
  & auxrad_stream) ! inout
!
! Description:
! To perform integration of radiative transfer equation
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
! ECMWF Research Dept. Tech. Memo. 425 (available from the librarian at ECMWF).
!
! Matricardi, M. 2005 The inclusion of aerosols and clouds in RTIASI,the
! ECMWF radiative transfer model for the infrared atmospheric sounding
! interferometer.
! ECMWF Research Dept. Tech. Memo. 474 (available from the librarian at ECMWF).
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
!  1.4     03/09/2004   Mods. for Vectorisation (D Salmond ECMWF & BCarruthers, Cray)
!  1.5     28/02/2005   Further mods to vectorisation (D Dent)
!  1.6     01/06/2005   Marco Matricardi (ECMWF):
!             --        IASI capability added.
!             --        Linear in tau approximation for RT equation introduced.
!             --        Solar radiation introduced for IASI and AIRS.
!  1.7     01/06/2006   Marco Matricardi (ECMWF):
!                       Multiple scattering in the infrared introduced for
!                       water clouds,cirrus clouds and aerosols.
!  1.8     26/01/2007   Removed polarisation (R Saunders)
!  1.9     08/03/2007   Reintroduced overcast cloud (R Saunders)
!  1.10    13/07/2007   Added extra variables requested by P. Watts(RSaunders)
!  1.11    15/11/2007   Changed skin to surfair for overcast radiance calc (R Saunders)
!  1.12    27/11/2007   Optimised for NEC/IBM (D. Salmond)
!  1.13    21/12/2007   Added polarimetric option (R. Saunders)
!  1.14    27/02/2009   Profile levels to include ToA. Distinguish between
!                       layer arrays and level arrays - size, index labels,
!                       looping (P. Rayer)
!  1.15    17/04/2009   Model-top brought into calculation of source function (P.Rayer)
!  1.16    29/06/2009   Top-layer brought into layer looping to shorten code (P.Rayer)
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



Use rttov_types, Only : &
  & rttov_chanprof    ,&
  & rttov_coef        ,&
  & rttov_options     ,&
  & profile_Type      ,&
  & profile_aux       ,&
  & transmission_Type_aux      ,&
  & transmission_scatt_ir_type ,&
  & sunglint_type     ,&
  & radiance_Type     ,&
  & ircld_type        ,&
  & raytracing_type   ,&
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

Logical(Kind=jplm),  Intent(in)    :: addcosmic   ! switch for adding cosmic background
Type(rttov_options), Intent(in)    :: opts
Integer(Kind=jpim),  Intent(in)    :: nstreams                !
Type(rttov_chanprof), Intent(in) :: chanprof(:)     ! Channel indices
Type(profile_Type),  Intent(in)    :: profiles(:) ! Profiles
Real(Kind=jprb),     Intent(in)    :: emissivity(size(chanprof))   ! surface emmissivity
Real(Kind=jprb),     Intent(in)    :: reflectivity(size(chanprof)) ! surface reflectivity
Real(Kind=jprb),     Intent(in)    :: fresnrefl(size(chanprof))
Logical(Kind=jplm),  Intent(in)    :: sun(size(chanprof))
Type(ircld_type),    Intent(in)    :: ircld
Type(raytracing_type),intent(in)   :: raytracing
Type(sunglint_Type), Intent(in)    :: sunglint
Type(transmission_Type_aux), Intent(in):: transmission_aux            ! transmittances and single-layer od
type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream
Type(radiance_aux),  Intent(inout) :: auxrad_stream
Type(profile_aux) ,  Intent(in)    :: aux_prof ! auxillary profiles info.
Type(rttov_coef),    Intent(in)    :: coef
Type(radiance_Type), Intent(inout) :: rad    ! radiances (mw/cm-1/ster/sq.m) and BTs
Type(radiance_aux),  Intent(inout) :: auxrad ! auxillary radiances


!INTF_END

#include "rttov_calcbt.intfb.h"
#include "rttov_calcrad.intfb.h"


!
!local variables:
Real(Kind=jprb) :: rad_tmp,dtau_lay,daux_lay
Real(Kind=jprb) :: b1_2,b2_2,b3_2
Real(Kind=jprb) :: b1_3,b2_3,b3_3
Real(Kind=jprb) :: meanrad_up
Real(Kind=jprb) :: meanrad_down
Real(Kind=jprb) :: z4pi_r, pi_r
Real(Kind=jprb) :: rad_up(profiles(1) % nlayers,0:nstreams)
Real(Kind=jprb) :: rad_dwn(profiles(1) % nlayers,0:nstreams)

Integer(Kind=jpim) :: i,lev,levm1,chan,prof,ist, lay, lay1
Integer(Kind=jpim) :: pol_id       ! polarisation indice
Real(Kind=jprb) :: cfraction(size(chanprof))        ! cloud fraction
Real(Kind=jprb) :: pfraction(size(chanprof))        !

! Type(profile_aux),   Pointer   :: aux ! pointer on auxillary radiances

! integer(Kind=jpim) :: iv1lev(size(chanprof))
integer(Kind=jpim) :: iv2lev(size(chanprof)), iv2lay(size(chanprof))
integer(Kind=jpim) :: iv3lev(size(chanprof)), iv3lay(size(chanprof))

Real(Kind=jprb) :: tau_lev, tausun_lev
Real(Kind=jprb) :: tau_levm1, tausun_levm1
Real(Kind=jprb) :: tau_lev_r
Real(Kind=jprb) :: tau_lev_rm1
Real(Kind=jprb) :: od_singlelayer_r
  Integer(Kind=jpim) :: nchannels  ! Number of radiances computed (channels used * profiles)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------
! initialise radiance structure cloud flag


! rad % lcloud = addcloud
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE',0_jpim,ZHOOK_HANDLE)
  nchannels = size(chanprof)

z4pi_r = 1.0_JPRB/(4._jprb*pi)
pi_r = 1.0_JPRB/pi

!----------------------------
!1. calculate layer radiances
!----------------------------

meanrad_up=0.0_JPRB
Call rttov_calcrad( &
  & addcosmic,    &!in
  & chanprof,     &!in
  & profiles,     &!in
  & coef,         &!in
  & auxrad%cosmic,   &!out
  & auxrad%skin,     &!out
  & auxrad%surfair,  &!out
  & auxrad%air      ) !out

rad%clear(:)=0._jprb
rad%cloudy(:)=0._jprb
rad%up(:,:)=0._jprb   ! Extra Phil Watts params
rad%down(:,:)=0._jprb !
rad%surf(:,:)=0._jprb !
auxrad_stream%cloudy(:,:)=0._jprb

!-------------------------------------
!2. calculate atmospheric contribution
!-------------------------------------

! loops switched for vectorisation on NEC - switch back for scalar machines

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

    lev  =lay+1
    levm1=lay

    tau_lev=transmission_aux % tau_level(lev,ist,i)
    tau_levm1=transmission_aux % tau_level(levm1,ist,i)

    ! NB if transmission_aux threshold set by coef file, transmittance may be set to negative value
    if( tau_levm1 >=0.0_JPRB .and. tau_lev<0.0_JPRB) then
      ! at transmission_aux threshold - treat as upward contribution from BB surface
      rad_up(lay,ist)=0.5_JPRB*(auxrad%air(lev,i)+auxrad%air(levm1,i) )  * &
        & ( tau_levm1 - tau_lev )
      rad_dwn(lay,ist) = 0.0_JPRB
    else
      if(transmission_aux %od_singlelayer(lay,ist,i)<min_od .OR.        &
        & (tau_levm1 - tau_lev) <min_od )THEN
        ! layer absorption very small
        rad_up(lay,ist) = 0._JPRB
        rad_dwn(lay,ist)=0._JPRB
      else
        ! linear-in-tau calulation of the source function
        od_singlelayer_r=1.0_JPRB/transmission_aux %od_singlelayer(lay,ist,i)
        dtau_lay = tau_levm1 - tau_lev
        daux_lay = auxrad%air(lev,i)-auxrad%air(levm1,i)
        B1_2 = auxrad%air(levm1,i) * dtau_lay
        B2_2 = daux_lay * tau_lev
        B3_2 = daux_lay * dtau_lay * od_singlelayer_r

        rad_up(lay,ist)      = B1_2-B2_2+B3_2
        If ( tau_lev > min_tau ) Then
          tau_lev_r=1.0_JPRB/ tau_lev
          tau_lev_rm1=1.0_JPRB/tau_levm1
          rad_dwn(lay,ist) = ((B1_2-B3_2 )* tau_lev_rm1  + &
            & daux_lay ) * tau_lev_r
        Else
          rad_dwn(lay,ist) = 0.0_JPRB
        End If

      endif
    endif

    !---Scattering of the solar beam--------------------------------------------------

    if(opts%addaerosl.OR.opts%addclouds)then
      if(sun(i))then

        tausun_lev=transmission_aux % tausun_level(lev,ist,i)
        tausun_levm1=transmission_aux % tausun_level(levm1,ist,i)

          !----------------Upward single scattering of the solar beam-----------------------
          !
        auxrad_stream%fac1_2(lay,ist,i)=                          &
          & coef % ss_solar_spectrum(chan)                      * &
          & transmission_scatt_ir_stream%azphacup(ist,i,lay)*z4pi_r

        auxrad_stream%fac2_2(lay,ist,i)=                          &
          & transmission_scatt_ir_stream%ssa(ist,i,lay)

        auxrad_stream%fac3_2(lay,ist,i)=                          &
          & raytracing%pathsat(lay,prof)                       / &
          & (raytracing%pathsun(lay,prof)+raytracing%pathsat(lay,prof))

        auxrad_stream%fac4_2(lay,ist,i)=                          &
          & exp(-transmission_aux % odsun_singlelayer(lay,ist,i))


        auxrad_stream%fac5_2(lay,ist,i)=                          &
          & exp(-transmission_aux % od_singlelayer(lay,ist,i))


        auxrad_stream%fac6_2(lay,ist,i)=                          &
          & coef % ss_solar_spectrum(chan)                      * &
          & transmission_scatt_ir_stream%azphacdo(ist,i,lay)*z4pi_r

        rad_up(lay,ist)    =   rad_up(lay,ist)+                     &
          & auxrad_stream%fac1_2(lay,ist,i)                       * &
          & auxrad_stream%fac2_2(lay,ist,i)                       * &
          & auxrad_stream%fac3_2(lay,ist,i)                       * &
          & (tausun_levm1 - tausun_lev)

          !-------------------Downward single scattering of the solar beam------------------

        if(raytracing%pathsat(lay,prof) /=                             &
          & raytracing%pathsun(lay,prof))then

          auxrad_stream%fac7_2(lay,ist,i) =                       &
            & raytracing%pathsat(lay,prof)                        / &
            & (raytracing%pathsun(lay,prof)                       - &
            & raytracing%pathsat(lay,prof))
          if(lay == 1 .or. tau_lev>min_tau)then
            rad_dwn(lay,ist)  = rad_dwn(lay,ist)+                     &
              & auxrad_stream%fac6_2(lay,ist,i)               * &
              & auxrad_stream%fac2_2(lay,ist,i)               * &
              & auxrad_stream%fac7_2(lay,ist,i)               * &
              & (auxrad_stream%fac5_2(lay,ist,i)              - &
              & auxrad_stream%fac4_2(lay,ist,i))              * &
              & tausun_levm1 / (tau_levm1 * tau_lev)
            if(lay ==1 ) then
                auxrad_stream%down(ist,lay,i)= rad_dwn(lay,ist)
                auxrad_stream%down_ref(ist,lay,i)= auxrad_stream%down(ist,lay,i)
                if(auxrad_stream%down(ist,lay,i)<0._jprb) auxrad_stream%down(ist,lay,i)=0._jprb
            endif
          else
              rad_dwn(lay,ist)=0._jprb
          endif
        else
          if(lay == 1 .or. tau_lev>min_tau)then
            rad_dwn(lay,ist)  =   rad_dwn(lay,ist)           + &
              & auxrad_stream%fac6_2(lay,ist,i)               * &
              & auxrad_stream%fac2_2(lay,ist,i)               * &
              & auxrad_stream%fac4_2(lay,ist,i)               * &
              & tausun_levm1* &
              & transmission_aux % odsun_singlelayer(lay,ist,i)   / &
              & (tau_levm1 * tau_lev)
            if(lay ==1 ) then
                auxrad_stream%down_ref(ist,lay,i)= auxrad_stream%down(ist,lay,i)
                if(auxrad_stream%down(ist,lay,i)<0._jprb) auxrad_stream%down(ist,lay,i)=0._jprb
            endif

          else
            rad_dwn(lay,ist)=0.
          endif
        endif
      endif
    endif


    if(lay ==1) then
      auxrad_stream%up(ist,lay,i) = rad_up(lay,ist)
      auxrad_stream%down(ist,lay,i) = rad_dwn(lay,ist)
    else
      auxrad_stream%up(ist,lay,i) =                                 &
      & auxrad_stream%up(ist,lay-1,i) + rad_up(lay,ist)
    auxrad_stream%down(ist,lay,i) =                               &
      & auxrad_stream%down(ist,lay-1,i) + rad_dwn(lay,ist)
    if(opts%addaerosl.OR.opts%addclouds)then
      if(sun(i))then
        auxrad_stream%down_ref(ist,lay,i)  =                    &
          & auxrad_stream%down(ist,lay,i)

        if(auxrad_stream%down(ist,lay,i)<0._jprb)then
          auxrad_stream%down(ist,lay,i)=0._jprb
        endif
      endif
    endif
  endif
  end do
End Do

        !---As before, but running atmospheric columns (streams) carrying different cloudy layers-------------------------

Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan
  do ist=1,ircld%nstream(prof)
    Do lay = 1, profiles(1) % nlayers

      lev  =lay+1
      levm1=lay

      tau_lev=transmission_aux % tau_level(lev,ist,i)
      tau_levm1=transmission_aux % tau_level(levm1,ist,i)

      ! NB if transmission_aux threshold set by coef file, transmittance may be set to negative value
      if( tau_levm1 >=0.0_JPRB .and. tau_lev<0.0_JPRB) then
      ! at transmission_aux threshold - treat as upward contribution from BB surface
          rad_up(lay,ist)=0.5_JPRB*(auxrad%air(lev,i)+auxrad%air(levm1,i) )  * &
            & ( tau_levm1 - tau_lev)
          rad_dwn(lay,ist) = 0.0_JPRB
       else
          if(transmission_aux %od_singlelayer(lay,ist,i)<min_od .OR.        &
            & (tau_levm1 - tau_lev)<min_od )THEN
! layer absorption very small
             rad_up(lay,ist) = 0._JPRB
             rad_dwn(lay,ist)=0._JPRB
          else
! linear-in-tau calulation of the source function
            od_singlelayer_r=1.0_JPRB/transmission_aux %od_singlelayer(lay,ist,i)
            dtau_lay = tau_levm1 - tau_lev
            daux_lay = auxrad%air(lev,i)-auxrad%air(levm1,i)
            B1_2 = auxrad%air(levm1,i) *dtau_lay
            B2_2 = daux_lay * tau_lev
            B3_2 = daux_lay * dtau_lay * od_singlelayer_r

            rad_up(lay,ist)      = B1_2-B2_2+B3_2
            If ( tau_lev > min_tau ) Then
              tau_lev_rm1=1.0_JPRB/tau_levm1
              tau_lev_r=1.0_JPRB/tau_lev
              rad_dwn(lay,ist) = ((B1_2-B3_2 )* tau_lev_rm1  + &
                & daux_lay ) * tau_lev_r
            Else
              rad_dwn(lay,ist) = 0.0_JPRB
            End If

!            if(i==1)print*,rad_up(lay,ist),lay,ist
!            if(i==1)print*,rad_dwn(lay,ist),lay,ist

          endif
        endif

        !---Scattering of the solar beam--------------------------------------------------

        if(opts%addaerosl.OR.opts%addclouds)then
          if(sun(i))then

            tausun_lev=transmission_aux % tausun_level(lev,ist,i)
            tausun_levm1=transmission_aux % tausun_level(levm1,ist,i)

            !----------------Upward single scattering of the solar beam-----------------------
            !
            auxrad_stream%fac1_2(lay,ist,i)=                          &
              & coef % ss_solar_spectrum(chan)                      * &
              & transmission_scatt_ir_stream%azphacup(ist,i,lay)*z4pi_r

            auxrad_stream%fac2_2(lay,ist,i)=                          &
              & transmission_scatt_ir_stream%ssa(ist,i,lay)

            auxrad_stream%fac3_2(lay,ist,i)=                          &
              & raytracing%pathsat(lay,prof)                       / &
              & (raytracing%pathsun(lay,prof)+raytracing%pathsat(lay,prof))

            auxrad_stream%fac4_2(lay,ist,i)=                          &
              & exp(-transmission_aux % odsun_singlelayer(lay,ist,i))


            auxrad_stream%fac5_2(lay,ist,i)=                          &
              & exp(-transmission_aux % od_singlelayer(lay,ist,i))


            auxrad_stream%fac6_2(lay,ist,i)=                          &
              & coef % ss_solar_spectrum(chan)                      * &
              & transmission_scatt_ir_stream%azphacdo(ist,i,lay)*z4pi_r

            rad_up(lay,ist)    =   rad_up(lay,ist)+                     &
              & auxrad_stream%fac1_2(lay,ist,i)                       * &
              & auxrad_stream%fac2_2(lay,ist,i)                       * &
              & auxrad_stream%fac3_2(lay,ist,i)                       * &
              & (tausun_levm1 - tausun_lev)

            !-------------------Downward single scattering of the solar beam------------------

            if(raytracing%pathsat(lay,prof) /=                             &
              & raytracing%pathsun(lay,prof))then

              auxrad_stream%fac7_2(lay,ist,i) =                       &
                & raytracing%pathsat(lay,prof)                        / &
                & (raytracing%pathsun(lay,prof)                       - &
                & raytracing%pathsat(lay,prof))

              if(lay == 1 .or. transmission_aux %tau_level(lev,ist,i)>min_tau)then
                rad_dwn(lay,ist)  = rad_dwn(lay,ist)+                     &
                  & auxrad_stream%fac6_2(lay,ist,i)               * &
                  & auxrad_stream%fac2_2(lay,ist,i)               * &
                  & auxrad_stream%fac7_2(lay,ist,i)               * &
                  & (auxrad_stream%fac5_2(lay,ist,i)              - &
                  & auxrad_stream%fac4_2(lay,ist,i))              * &
                  & tausun_levm1 / (tau_levm1 * tau_lev)
                if(lay ==1 ) then
                  auxrad_stream%down(ist,lay,i)= rad_dwn(lay,ist)
                  auxrad_stream%down_ref(ist,lay,i)= auxrad_stream%down(ist,lay,i)
                  if(auxrad_stream%down(ist,lay,i)<0._jprb) auxrad_stream%down(ist,lay,i)=0._jprb
              endif
              else
                rad_dwn(lay,ist)=0._jprb
              endif
              else
              if(lay == 1 .or. transmission_aux %tau_level(lev,ist,i)>min_tau)then
                rad_dwn(lay,ist)  =   rad_dwn(lay,ist)                 + &
                  & auxrad_stream%fac6_2(lay,ist,i)               * &
                  & auxrad_stream%fac2_2(lay,ist,i)               * &
                  & auxrad_stream%fac4_2(lay,ist,i)               * &
                  & tausun_levm1 * &
                  & transmission_aux % odsun_singlelayer(lay,ist,i)   / &
                  & (tau_levm1 * tau_lev)
                if(lay ==1 ) then
                  auxrad_stream%down_ref(ist,lay,i)= auxrad_stream%down(ist,lay,i)
                  if(auxrad_stream%down(ist,lay,i)<0._jprb) auxrad_stream%down(ist,lay,i)=0._jprb
              endif
              else
                rad_dwn(lay,ist)=0._jprb
              endif
            endif
          endif
        endif
    end do
  end do

  do ist=1,ircld%nstream(prof)
    Do lay = 1, profiles(1) % nlayers
    if(lay ==1) then
      auxrad_stream%up(ist,lay,i) = rad_up(lay,ist)
      auxrad_stream%down(ist,lay,i) = rad_dwn(lay,ist)
    else
      auxrad_stream%up(ist,lay,i) =                                 &
        & auxrad_stream%up(ist,lay-1,i) + rad_up(lay,ist)
      auxrad_stream%down(ist,lay,i) =                               &
        & auxrad_stream%down(ist,lay-1,i) + rad_dwn(lay,ist)
      if(opts%addaerosl.OR.opts%addclouds)then
        if(sun(i))then
          auxrad_stream%down_ref(ist,lay,i)  =                    &
            & auxrad_stream%down(ist,lay,i)

          if(auxrad_stream%down(ist,lay,i)<0._jprb)then
            auxrad_stream%down(ist,lay,i)=0._jprb
          endif
        endif
      endif
    endif
    end do
  end do
End Do


! Fill additional output arrays for Phil Watts--------------
! --- for continuity with past, still exclude model top from arrays
#ifdef RTTOV_ARCH_VECTOR
Do lay = 2 , profiles(1) % nlayers
!cdir nodep
  Do i = 1, nchannels
#else
Do i = 1, nchannels
  Do lay = 2 , profiles(1) % nlayers
#endif
    lev=lay+1

    If ( transmission_aux % tau_level(lev,0,i) > min_tau ) Then
      rad%down(lay,i) = auxrad_stream%down(0,lay,i) * transmission_aux % tau_level(lev,0,i)
    Else
      rad%down(lay,i) = rad%down(lay-1,i)
    Endif
    rad%surf(lay,i) = auxrad%air(lev,i)
  End Do
enddo
!-----------------------------------------------------------
!
Do i = 1, nchannels
  prof=chanprof(i)%prof
  !    aux  => aux_prof( chanprof(i)%prof )
  cfraction(i) = aux_prof % s (prof)%cfraction
  pfraction(i) = aux_prof % s (prof)%pfraction_surf

! case-1: surf lies above lev=nlevels
  iv3lev(i) = aux_prof % s (prof) % nearestlev_surf - 1   ! lowest lev above surf
  iv2lev(i) = aux_prof % s (prof) % nearestlev_surf       ! highest lev below surf
!  iv1lev(i) = min( profiles(1) % nlayers, iv3lev(i) ) ! not used

! case-2: surf lies below lev=nlevels
  If ( pfraction(i) < 0.0_JPRB ) &
        & iv3lev(i) = iv3lev(i) + 1    ! iv3lev=iv2lev=lowest lev above surf

! same layer as that numbered by  iv2 in RTTOV-9
   iv2lay(i) = iv2lev(i) -1
! same layer as that numbered by  iv3 in RTTOV-9
   iv3lay(i) = iv3lev(i) -1
End Do

!-------------------------------------------------------------------------------
!2.3 near-surface layer
!-------------------------------------------------------------------------------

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
  ! add upward and downward parts

    lay = iv3lay(i)
    lev = iv3lev(i)
    if(pfraction(i) < 0.0_JPRB )then
! case-2: surf lies below lev=nlevels
!         iv3lev=iv2lev=nlevels
!         lev1 is nlevels
      lay1=iv3lay(i)
    else
! case-1: surf lies above lev=nlevels
!         iv3lev is level above surf, iv2lev is level below surf
!         lev1 is level below surf
      lay1=iv3lay(i)+1
    endif


    if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.              &
      & transmission_aux % tau_surf(ist,i)<0._JPRB)then

      meanrad_up= 0.5_JPRB * ( auxrad%surfair(i) + auxrad%air(lev,i) )  * &
        & (transmission_aux % tau_level(lev,ist,i)                   - &
        & transmission_aux % tau_surf(ist,i))

      If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
       tau_lev_r=1.0_JPRB/transmission_aux % tau_level(lev,ist,i)
        rad_tmp=meanrad_up * (tau_lev_r * transmission_aux % tau_surf(ist,i) )
      Else
        rad_tmp = 0.0_JPRB
      End If

      meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp

      meanrad_up = auxrad_stream%up(ist,lay,i) + meanrad_up
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
      if (pol_id >= 6_jpim ) meanrad_up = 0.0_jprb

    else

      if(transmission_aux%od_sfrac(ist,i) < min_od .OR.                   &
        & ((transmission_aux % tau_level(lev,ist,i)                       - &
        & transmission_aux % tau_surf(ist,i))<min_od))THEN

        ! small optical depth or optical depth change set radiance to zero
        meanrad_up=0.0_JPRB
        rad_tmp=0.0_JPRB
        meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp
        meanrad_up   = auxrad_stream%up(ist,lay,i) + meanrad_up

! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up = 0.0_jprb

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


        meanrad_up=B1_3-B2_3+B3_3

        IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN

          rad_tmp= (B1_3-B3_3)                                        / &
            & (transmission_aux % tau_level(lev,ist,i)                    * &
            & transmission_aux % tau_surf(ist,i))                          + &
            & B2_3                                / &
            & (transmission_aux % tau_surf(ist,i))**2
        ELSE
          rad_tmp=0.0_JPRB
        ENDIF

        meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp

        meanrad_up   = auxrad_stream%up(ist,lay,i) + meanrad_up
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up = 0.0_jprb

      endif
    endif

    !---Scattering of the solar beam--------------------------------------------------

    if(opts%addaerosl.or.opts%addclouds)then
      if(sun(i))then

        !--------------Upward single scattering of the solar beam-------------------------

        auxrad_stream%fac1_3(ist,i)=                                &
          & coef % ss_solar_spectrum(chan)                               * &
          & transmission_scatt_ir_stream%azphacup(ist,i,lay)*z4pi_r

        auxrad_stream%fac2_3(ist,i)=                                &
          & transmission_scatt_ir_stream%ssa(ist,i,lay)

        auxrad_stream%fac3_3(ist,i)=                                &
          & raytracing%pathsat(lay,prof)                                / &
          & (raytracing%pathsun(lay,prof)+raytracing%pathsat(lay,prof))

        auxrad_stream%fac4_3(ist,i)=                                &
          & exp(-transmission_aux % odsun_sfrac(ist,i))

        auxrad_stream%fac5_3(ist,i)=                                &
          & exp(-transmission_aux % od_sfrac(ist,i))

        auxrad_stream%fac6_3(ist,i)=                                &
          & coef % ss_solar_spectrum(chan)                              * &
          & transmission_scatt_ir_stream%azphacdo(ist,i,lay)*z4pi_r

        meanrad_up   = meanrad_up + auxrad_stream%fac1_3(ist,i)   * &
          & auxrad_stream%fac2_3(ist,i)                           * &
          & auxrad_stream%fac3_3(ist,i)                           * &
          & (transmission_aux % tausun_level(lev,ist,i)               - &
          & transmission_aux % tausun_surf(ist,i))
! assume there is no atmospheric source term for 3rd/4th stokes vector elements
        if (pol_id >= 6_jpim ) meanrad_up = 0.0_jprb

        !--------------Downward single scattering of the solar beam-----------------------

          if(raytracing%pathsat(lay1,prof) /=                             &
            & raytracing%pathsun(lay1,prof))then
          auxrad_stream%fac7_3(ist,i)=                               &
            & raytracing%pathsat(lay1,prof)                         / &
            & (raytracing%pathsun(lay1,prof)                        - &
            & raytracing%pathsat(lay1,prof))
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+auxrad_stream%fac6_3(ist,i)    * &
              & auxrad_stream%fac2_3(ist,i)                       * &
              & auxrad_stream%fac7_3(ist,i)                       * &
              & (auxrad_stream%fac5_3(ist,i)                      - &
              & auxrad_stream%fac4_3(ist,i))                      * &
              & transmission_aux %tausun_level(lev,ist,i)             / &
              & (transmission_aux %tau_level(lev,ist,i)               * &
              & transmission_aux %tau_surf(ist,i))
          endif

          if(meanrad_down<0._jprb)then
            meanrad_down=0._jprb
          endif
        else
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+  auxrad_stream%fac6_3(ist,i)  * &
              & auxrad_stream%fac2_3(ist,i)                       * &
              & auxrad_stream%fac4_3(ist,i)                       * &
              & transmission_aux %tausun_level(lev,ist,i)             * &
              & transmission_aux % odsun_sfrac(ist,i)                 / &
              & (transmission_aux %tau_level(lev,ist,i)               * &
              & transmission_aux %tau_surf(ist,i))
          endif
          if(meanrad_down<0._jprb)then
            meanrad_down=0._jprb
          endif
        endif
      endif
    endif

  rad % clear(i) = meanrad_up +meanrad_down * reflectivity(i)           * &
    & transmission_aux % tau_surf(ist,i)                                * &
    & transmission_aux % tau_surf(ist,i)

!  if(i==1)print*,meanrad_up,meanrad_down,reflectivity(i),transmission_aux % tau_surf(ist,i)

  ! clear sky radiance without reflection term
  ! without surface contribution at this line

  rad % upclear(i) = meanrad_up
  !  Add extra output variables for Phil Watts----------------------
  If ( transmission_aux % tau_surf(0,i) > min_tau ) Then
    rad%down(iv2lay(i),i) = meanrad_down*transmission_aux%tau_surf(0,i)
  Else
    rad%down(iv2lay(i),i) = rad%down(iv3lay(i),i)
  Endif
  rad%surf(iv2lay(i),i) = auxrad%skin(i)
  !-----------------------------------------------------------------
  ! clear sky downwelling radiance
  rad % dnclear(i) = &
    & meanrad_down * transmission_aux % tau_surf(ist,i)

  ! reflected clear sky downwelling radiance
  rad % reflclear(i) = &
    & rad % dnclear(i) * ( reflectivity(i) )                             * &
    & transmission_aux % tau_surf(ist,i)
  auxrad_stream%up(ist,iv2lay(i),i) = meanrad_up

Enddo


Do i = 1, nchannels
  prof=chanprof(i)%prof
  chan=chanprof(i)%chan

  do ist=1,ircld%nstream(prof)

    ! add upward and downward parts

    lev = iv3lev(i)
    lay = iv3lay(i)
    if(pfraction(i) < 0.0_JPRB )then
      lay1=iv3lay(i)
    else
      lay1=iv3lay(i)+1
    endif


    if(transmission_aux % tau_level(lev,ist,i)>=0._JPRB.and.              &
      & transmission_aux % tau_surf(ist,i)<0._JPRB)then

      meanrad_up= 0.5_JPRB * ( auxrad%surfair(i) + auxrad%air(lev,i) )  * &
        & (transmission_aux % tau_level(lev,ist,i)                   - &
        & transmission_aux % tau_surf(ist,i))

      If ( transmission_aux % tau_surf(ist,i) > min_tau ) Then
        tau_lev_r=1.0_JPRB/transmission_aux % tau_level(lev,ist,i)
        rad_tmp=meanrad_up * (tau_lev_r * transmission_aux % tau_surf(ist,i) )
      Else
        rad_tmp = 0.0_JPRB
      End If

      meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp

      meanrad_up = auxrad_stream%up(ist,lay,i) + meanrad_up

    else

      if(transmission_aux%od_sfrac(ist,i) < min_od .OR.                   &
        & ((transmission_aux % tau_level(lev,ist,i)                       - &
        & transmission_aux % tau_surf(ist,i))<min_od))THEN

        ! small optical depth or optical depth change set radiance to zero
        meanrad_up=0.0_JPRB
        rad_tmp=0.0_JPRB
        meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp
        meanrad_up   = auxrad_stream%up(ist,lay,i) + meanrad_up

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

        meanrad_up=B1_3-B2_3+B3_3

        IF (transmission_aux % tau_surf(ist,i) > min_tau) THEN
          rad_tmp= (B1_3-B3_3)                                        / &
            & (transmission_aux % tau_level(lev,ist,i)                    * &
            & transmission_aux % tau_surf(ist,i))                          + &
            & B2_3                                / &
            & (transmission_aux % tau_surf(ist,i))**2
        ELSE
          rad_tmp=0.0_JPRB
        ENDIF

        meanrad_down = auxrad_stream%down(ist,lay,i) + rad_tmp

        meanrad_up   = auxrad_stream%up(ist,lay,i) + meanrad_up


      endif
    endif

    !---Scattering of the solar beam--------------------------------------------------

    if(opts%addaerosl.or.opts%addclouds)then
      if(sun(i))then

        !--------------Upward single scattering of the solar beam-------------------------

        auxrad_stream%fac1_3(ist,i)=                                &
          & coef % ss_solar_spectrum(chan)                               * &
          & transmission_scatt_ir_stream%azphacup(ist,i,lay)*z4pi_r

        auxrad_stream%fac2_3(ist,i)=                                &
          & transmission_scatt_ir_stream%ssa(ist,i,lay)

        auxrad_stream%fac3_3(ist,i)=                                &
          & raytracing%pathsat(lay,prof)                                / &
          & (raytracing%pathsun(lay,prof)+raytracing%pathsat(lay,prof))

        auxrad_stream%fac4_3(ist,i)=                                &
          & exp(-transmission_aux % odsun_sfrac(ist,i))

        auxrad_stream%fac5_3(ist,i)=                                &
          & exp(-transmission_aux % od_sfrac(ist,i))

        auxrad_stream%fac6_3(ist,i)=                                &
          & coef % ss_solar_spectrum(chan)                              * &
          & transmission_scatt_ir_stream%azphacdo(ist,i,lay)*z4pi_r

        meanrad_up   = meanrad_up + auxrad_stream%fac1_3(ist,i)   * &
          & auxrad_stream%fac2_3(ist,i)                           * &
          & auxrad_stream%fac3_3(ist,i)                           * &
          & (transmission_aux % tausun_level(lev,ist,i)               - &
          & transmission_aux % tausun_surf(ist,i))

        !--------------Downward single scattering of the solar beam-----------------------

        if(raytracing%pathsat(lay1,prof) /=                             &
          & raytracing%pathsun(lay1,prof))then

          auxrad_stream%fac7_3(ist,i)=                               &
            & raytracing%pathsat(lay1,prof)                         / &
            & (raytracing%pathsun(lay1,prof)                        - &
            & raytracing%pathsat(lay1,prof))


          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+auxrad_stream%fac6_3(ist,i)    * &
              & auxrad_stream%fac2_3(ist,i)                       * &
              & auxrad_stream%fac7_3(ist,i)                       * &
              & (auxrad_stream%fac5_3(ist,i)                      - &
              & auxrad_stream%fac4_3(ist,i))                      * &
              & transmission_aux %tausun_level(lev,ist,i)             / &
              & (transmission_aux %tau_level(lev,ist,i)               * &
              & transmission_aux %tau_surf(ist,i))
          endif

          if(meanrad_down<0._jprb)then
            meanrad_down=0._jprb
          endif
        else
          if(transmission_aux %tau_level(lev,ist,i)>min_tau)then
            meanrad_down=meanrad_down+  auxrad_stream%fac6_3(ist,i)  * &
              & auxrad_stream%fac2_3(ist,i)                       * &
              & auxrad_stream%fac4_3(ist,i)                       * &
              & transmission_aux %tausun_level(lev,ist,i)             * &
              & transmission_aux % odsun_sfrac(ist,i)                 / &
              & (transmission_aux %tau_level(lev,ist,i)               * &
              & transmission_aux %tau_surf(ist,i))
          endif
          if(meanrad_down<0._jprb)then
            meanrad_down=0._jprb
          endif
        endif
      endif
    endif

    auxrad_stream%cloudy(ist,i)=meanrad_up                          + &
      & meanrad_down*reflectivity(i)*transmission_aux % tau_surf(ist,i)    * &
      & transmission_aux % tau_surf(ist,i)
    auxrad_stream%up(ist,iv2lay(i),i) = meanrad_up

!    if(i==1)print*,meanrad_up,meanrad_down,reflectivity(i),transmission_aux % tau_surf(ist,i),ist

  End Do
Enddo

!-----------------------
!3. surface contribution
!-----------------------

Do i = 1, nchannels
!cdir nodep
  prof=chanprof(i)%prof
  do ist=1,ircld%nstream(prof)
    auxrad_stream%cloudy(ist,i)=auxrad_stream%cloudy(ist,i)  + &
      & emissivity(i) * transmission_aux % tau_surf(ist,i) * auxrad%skin(i)
  End Do
End Do

! clear sky radiance without reflection term
!cdir nodep
Do i = 1, nchannels
  prof=chanprof(i)%prof
  rad % clear(i) = rad % clear(i)                                      + &
    & emissivity(i) * transmission_aux % tau_surf(0,i) * auxrad%skin(i)
  rad % upclear(i) = rad % upclear(i) +&
    & emissivity(i) * transmission_aux % tau_surf(0,i) * auxrad%skin(i)
End Do


!--------------------------------
!4. solar contribution
!--------------------------------
if(coef%fmv_model_ver == 9)then
  ist=0
!cdir nodep
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    chan=chanprof(i)%chan
    if(sun(i))then
      if(profiles(prof)%skin%surftype==surftype_sea)then
        if(sunglint % s (prof)%windsp==0._jprb)then
          rad % clear(i) = rad % clear(i)                        + &
            & coef % ss_solar_spectrum(chan)           * &
            & sunglint % s (prof)%glint                     *  &
            & transmission_aux % tausun_surf(ist,i)  * &
            & fresnrefl(i)                          * &
            & cos(profiles(prof)%sunzenangle           * &
            & deg2rad)*pi_r
        else
          rad % clear(i) = rad % clear(i)                        + &
            & coef % ss_solar_spectrum(chan)           * &
            & sunglint % s (prof)%glint                     *  &
            & transmission_aux % tausun_surf(ist,i)  * &
            & fresnrefl(i)
        endif
      else if (profiles(prof)%skin%surftype==surftype_land)then
        rad % clear(i) = rad % clear(i) + reflectivity(i)        *  &
          & transmission_aux % tausun_surf(ist,i)  * &
          & coef % ss_solar_spectrum(chan)           * &
          & cos(profiles(prof)%sunzenangle*deg2rad)*pi_r
      endif
    endif
  enddo

  Do i = 1, nchannels
    prof=chanprof(i)%prof
    chan=chanprof(i)%chan
    do ist=1,ircld%nstream(prof)
      if(sun(i))then
        if(profiles(prof)%skin%surftype==surftype_sea)then
          if(sunglint % s (prof)%windsp==0._jprb)then
            auxrad_stream%cloudy(ist,i)=                       &
              & auxrad_stream%cloudy(ist,i)        + &
              & coef % ss_solar_spectrum(chan)           * &
              & sunglint % s (prof)%glint                     * &
              & transmission_aux % tausun_surf(ist,i)  * &
              & fresnrefl(i)                          * &
              & cos(profiles(prof)%sunzenangle           * &
              & deg2rad)*pi_r
          else
            auxrad_stream%cloudy(ist,i)=                       &
              & auxrad_stream%cloudy(ist,i)        + &
              & coef % ss_solar_spectrum(chan)           * &
              & sunglint % s (prof)%glint                     *  &
              & transmission_aux % tausun_surf(ist,i)  * &
              & fresnrefl(i)
          endif
        else if (profiles(prof)%skin%surftype==surftype_land)then
          auxrad_stream%cloudy(ist,i)=                         &
            & auxrad_stream%cloudy(ist,i)        + &
            & reflectivity(i)                          *  &
            & transmission_aux % tausun_surf(ist,i)  * &
            & coef % ss_solar_spectrum(chan)           * &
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
  ist=0
!cdir nodep
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    rad % clear(i) = rad % clear(i) +reflectivity(i) * auxrad%cosmic(i)* &
      & transmission_aux % tau_surf(ist,i)              * &
      & transmission_aux % tau_surf(ist,i)
  enddo
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    do ist=1,ircld%nstream(prof)
      auxrad_stream%cloudy(ist,i)=auxrad_stream%cloudy(ist,i)+ &
        & reflectivity(i) * auxrad%cosmic(i)                * &
        & transmission_aux % tau_surf(ist,i)              * &
        & transmission_aux % tau_surf(ist,i)
    enddo
  enddo
Endif


!---------------------------------------------------
!6. calculate overcast and "simple" cloudy radiances
!---------------------------------------------------
!---------------
!6.1 Upward part
!---------------
! (levels, channels)
! overcast radiance at given cloud top
! rad % overcast(:,:) = auxrad_stream%up(0,:,:) + auxrad%air(:,:) * transmission_aux % tau_level(:,0,:)
rad%up(:,1:nchannels)= auxrad_stream%up(0,:,1:nchannels)  ! Phil Watts parameter

Do i = 1, nchannels
!cdir nodep
  Do lay=1,profiles(1)%nlayers
    lev = lay+1
    rad % overcast(lay,i) = auxrad_stream%up(0,lay,i) + auxrad%air(lev,i) * transmission_aux % tau_level(lev,0,i)
  Enddo
Enddo

!cdir nodep
Do i = 1, nchannels
  prof=chanprof(i)%prof
  !    aux  => aux_prof( chanprof(i)%prof )
  lay = aux_prof % s (prof) % nearestlev_surf-1
  rad % overcast(lay,i) = auxrad_stream%up(0,lay,i) + transmission_aux % tau_surf(0,i) * auxrad%surfair(i)

  !--------------------------------------------
  !6.2 Interpolate to given cloud-top pressures
  !--------------------------------------------

!  lev = aux_prof( prof) % nearestlev_ctp
  lay = aux_prof % s (prof) % nearestlev_ctp-1
  rad%cloudy(i) = rad % overcast(lay,i) * (1.0_JPRB-aux_prof % s (prof) % pfraction_ctp) + &
    & rad % overcast(lay-1,i) * (aux_prof % s (prof) % pfraction_ctp)
End Do

!----------------------------------------
!7. calculate complex cloudy radiances
!----------------------------------------

If(opts%addaerosl.OR.opts%addclouds)then
  rad % cloudy=0.
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    do ist=1,ircld%nstream(prof)
      if(ist==1)then
        rad % cloudy(i)=auxrad_stream % cloudy(ist,i)                  * &
          & (ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof))
      else
        rad % cloudy(i)=rad % cloudy(i)                                      + &
          & auxrad_stream % cloudy(ist,i)                  * &
          & (ircld%xstr(ist+1,prof)-ircld%xstr(ist,prof))
      endif
    enddo
  End do
!cdir nodep
  Do i = 1, nchannels
    prof=chanprof(i)%prof
    rad % cloudy(i)=rad % cloudy(i)+rad % clear(i)*ircld%XSTRCLR(prof)
  End do

Endif

!---------------------------
!8. calculate total radiance
!---------------------------

If(opts%addaerosl.OR.opts%addclouds)then
  rad % total(:) = rad%cloudy(:)
Else
  if(.not.opts%addpc)then
    rad % total(1:nchannels) = rad%clear(1:nchannels) + cfraction(:) * &
     & ( rad%cloudy(1:nchannels) - rad%clear(1:nchannels) )
  else
    rad % total(1:nchannels) = rad%clear(1:nchannels)
  endif
Endif
!-----------------------------------------------
!9. convert radiances to brightness temperatures
!-----------------------------------------------

Call rttov_calcbt( &
  & chanprof,   &! in
  & coef,       &! in
  & rad        ) ! inout
IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATE',1_jpim,ZHOOK_HANDLE)


End Subroutine rttov_integrate
