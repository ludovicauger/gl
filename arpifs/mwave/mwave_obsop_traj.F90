subroutine mwave_obsop_traj (kobs, klev, kmaxchannels, &  ! in    : dimensions       
                      & yd_mwave_rad )

!     4D-Var in clouds/precipitation for microwave radiances 

!     Observation operator tasks for trajectories only, performed 
!     when bias correction and simulated observation are available

!     Modifications: 
!     12-Aug-2010    Alan Geer  First version (moved from mwave_obsop)  
!     20-Apr-2011    Alan Geer  AMSU-A new error model
!     21-Dec-2012    Alan Geer  Remove "excess-snow" check for high frequencies
!     09-Aug-2013    Alan Geer  MHS; sea-ice
!     02-Jun-2014    Niels Bormann  ATMS all-sky
!     11-Nov-2014    H. Lawrence add mwhs-2
!     16-Dec-2014    A. Geer    More generic treatment of cloud-proxy computation

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_rad_type, mwave_id, mwave_serious, mwave_error_model,              &
                  & cldbit_cloud, cldbit_rain,                                               &
                  & mwave_chan_imager, mwave_cold_sector, mwave_new_cold_sector, mwave_land, &
                  & mwave_excess_si, rlimit_si, mwave_obs_sea_ice, mwave_ifs_sea_ice, mwave_sea_ice_assim, &
                  & mwave_snow_assim, cprox_type_p37, cprox_type_lwp, cprox_type_si
use parmwave, only: nmwave_p, imwave_p_obs, imwave_p_sim, & 
                  & imwave_tcwv, imwave_tclw, imwave_tciw, imwave_swp, imwave_theta700, imwave_thetasfc  
use yomct0  , only: lscreen
use yomancs,  only: rmdi

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kobs, klev, kmaxchannels
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (:)

!* OTHER
integer (kind=jpim) :: i, inchan, ich, jsat, i91, i150, i37v, i37h

real    (kind=jprb), dimension (kmaxchannels)      :: zsafe_bias
real    (kind=jprb) :: zd37_clr
real    (kind=jprb) :: zmcprox

real(kind=jprb) :: zlwp
logical         :: llcloud, ll37_obs, llwp_obs, ll37_fg, llwp_fg 
integer (kind=jpim) :: itbcloud 
real    (kind=jprb) :: ztotal_cloud, zcloud_water_fraction
real    (kind=jprb) :: zsi_clear

logical :: llprocess

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
real(kind=jprb), external :: mwave_lwp
logical,         external :: mwave_cloud

if (lhook) call dr_hook ('MWAVE_OBSOP_TRAJ',0,zhook_handle)

!* Loop over all data
do i = 1, kobs

  jsat   = yd_mwave_rad (i) % isat
  inchan = mwave_id (jsat) % nchannels 

  ! Setup channel indices for clarity
  i91  = mwave_id(jsat) % i91h
  i150 = mwave_id(jsat) % i150h
  i37v = mwave_id(jsat) % i37v
  i37h = mwave_id(jsat) % i37h

  !* Process any profile with at least one channel with no serious errors
  llprocess = .false.
  do ich = 1, inchan
    if ( .not. mwave_serious(yd_mwave_rad (i) % screen(ich)) ) then 
      llprocess = .true.
      exit
    endif
  enddo

  if (llprocess) then 

    ! Make bias safe for use in following computations (remove RMDIs)
    zsafe_bias(1:inchan) = yd_mwave_rad (i) % bias (1:inchan)
    where ( zsafe_bias(1:inchan) == RMDI ) zsafe_bias(1:inchan) = 0.0_JPRB
 
    if ( .NOT. btest(yd_mwave_rad (i) % screen(1), mwave_land) )  then  

    ! Ocean, sea-ice

      itbcloud = 0
      if ( mwave_id(jsat) % cprox_type_ocean == cprox_type_p37 .or.  &
           mwave_id(jsat) % cprox_type_ocean == cprox_type_lwp ) then

      ! Perform simple cloud and rain tests on the brightness temperatures
      llcloud = mwave_cloud(inchan, yd_mwave_rad (i) % obs (1:inchan), &
        & yd_mwave_rad (i) % zenith, mwave_id(jsat) % sensid, zlwp, ll37_obs, llwp_obs, .true.) 
      llcloud = mwave_cloud(inchan, yd_mwave_rad (i) % fw  (1:inchan) + zsafe_bias(1:inchan), &
        & yd_mwave_rad (i) % zenith, mwave_id(jsat) % sensid, zlwp, ll37_fg,  llwp_fg,  .true.) 

      ! Pack a bitfield with the test results (see yommwave.F90)
      if(llwp_obs) itbcloud = ibset(itbcloud,cldbit_cloud) 
      if(llwp_fg ) itbcloud = ibset(itbcloud,cldbit_cloud + 1) 
      if(ll37_obs) itbcloud = ibset(itbcloud,cldbit_rain) 
      if(ll37_fg ) itbcloud = ibset(itbcloud,cldbit_rain + 1) 

      endif
      yd_mwave_rad (i) % tbcloud = itbcloud

      ! Derive cloud proxies from TB 
      if( any(btest(yd_mwave_rad (i) % screen(1:inchan), mwave_obs_sea_ice)) .or. &
        & any(btest(yd_mwave_rad (i) % screen(1:inchan), mwave_ifs_sea_ice)) .or. &
        & any(btest(yd_mwave_rad (i) % screen(1:inchan), mwave_sea_ice_assim)) ) then

        ! Sea ice: cloud retrievals and scatter indexes don't make sense. 
        ! We'll use a constant error as if clear-sky - AJGDB
        yd_mwave_rad (i) % cprox(imwave_p_obs) = 0.0_JPRB
        yd_mwave_rad (i) % cprox(imwave_p_sim) = 0.0_JPRB

      else

        if( mwave_id(jsat) % cprox_type_ocean == cprox_type_lwp ) then 

          ! --- Microwave sounders, e.g. AMSU-A  ---
          ! Use LWP "retrieval" as cloud indicator. 

          if(lscreen) then          
            yd_mwave_rad (i) % cprox (imwave_p_obs) = mwave_lwp(inchan, &
              & yd_mwave_rad(i) % obs (1:inchan), &
              & yd_mwave_rad(i) % zenith, mwave_id(jsat) % sensid, .true., .true. )
            if(yd_mwave_rad (i) % cprox (imwave_p_obs) == rmdi) & ! treat failed LWP as cloudy
              & yd_mwave_rad (i) % cprox (imwave_p_obs) = 10.0_JPRB
          endif

          yd_mwave_rad (i) % cprox (imwave_p_sim) = mwave_lwp(inchan, &
            & yd_mwave_rad(i) % fw (1:inchan) + zsafe_bias(1:inchan), &
            & yd_mwave_rad(i) % zenith, mwave_id(jsat) % sensid, .true., .true. )
          if(yd_mwave_rad (i) % cprox (imwave_p_sim) == rmdi) & ! treat failed LWP as cloudy
            & yd_mwave_rad (i) % cprox (imwave_p_sim) = 10.0_JPRB

        elseif( mwave_id(jsat) % cprox_type_ocean == cprox_type_si ) then 

          ! --- MHS, MWHS-2, ATMS etc.: use 91 - 157 GHz difference (SI) but remove the 
          ! simulated clear sky part => "Ocean SI" --- This removes a strong component due to 
          ! water vapour over ocean, which gives unwanted x-scan dependence 

          zsi_clear = (yd_mwave_rad (i) % clr (i91)  + zsafe_bias(i91)) &
                  & - (yd_mwave_rad (i) % clr (i150) + zsafe_bias(i150))

          yd_mwave_rad (i) % cprox (imwave_p_sim) = &
            &   (yd_mwave_rad (i) % fw (i91)  + zsafe_bias(i91)) &
            & - (yd_mwave_rad (i) % fw (i150) + zsafe_bias(i150)) &
            & - zsi_clear

          if (lscreen) then
            yd_mwave_rad (i) % cprox (imwave_p_obs) = &
            & yd_mwave_rad (i) % obs (i91) - yd_mwave_rad (i) % obs (i150) - zsi_clear
          endif

        elseif( mwave_id(jsat) % cprox_type_ocean == cprox_type_p37 ) then 

          ! --- Microwave imagers ---
          ! Calculate normalised polarisation differences (e.g. Petty 1994, Meteor. Atm. Phy.)
          ! Bias correction is to the model in this instance, in case of erroneous offsets 
          ! between channels, but anyway a 2K bias doesn't matter in up to 80K signal.
          zd37_clr = yd_mwave_rad (i) % clr (i37v) - yd_mwave_rad (i) % clr (i37h)
          if ( zd37_clr > 0.0_JPRB) then

            if(lscreen) then
              ! First trajectory - can calculate only here when all obs channels available
              yd_mwave_rad (i) % cprox (imwave_p_obs) = 1.0_JPRB - ( 1.0_JPRB / zd37_clr ) * &
                &  ( yd_mwave_rad (i) % obs (i37v) - yd_mwave_rad (i) % obs (i37h) )
                
                ! AJGDB for the future - it would be much better to bias correct first, so as to 
                ! be consistent with modelled P37. For example, AMSR-E has big v/h biases.  
                !&   yd_mwave_rad (i) % obs  (i37v) - zsafe_bias (i37v)  &
                !& - yd_mwave_rad (i) % obs  (i37h) + zsafe_bias (i37h) ) 

            endif

            yd_mwave_rad (i) % cprox (imwave_p_sim) = 1.0_JPRB - ( 1.0_JPRB / zd37_clr ) * &
              &  ( yd_mwave_rad (i) % fw (i37v) - yd_mwave_rad (i) % fw (i37h) ) 

          else
            yd_mwave_rad (i) % cprox (1:nmwave_p) = 0.0_JPRB ! Pretend it's clear.
          endif

        else
          yd_mwave_rad (i) % cprox(imwave_p_obs) = 0.0_JPRB
          yd_mwave_rad (i) % cprox(imwave_p_sim) = 0.0_JPRB
        endif
      endif

      ! Avoid cold sectors in winter - model just can't produce enough liquid cloud
      ! See Tech. Memo. 620, section 2.6
      ! Identified by (i)   TCWV < 15 kg m^-2 (ii) CWF < 0.5 
      !               (iii) Total hydrometeors > 0.01 kg m^-2
      ! Do only in screening, to avoid "contaminating" huge numbers of obs
      if (.FALSE.) then

        ztotal_cloud = sum (yd_mwave_rad (i) % diag (imwave_tclw:imwave_tciw))
        if ( ztotal_cloud > 1.0E-12_JPRB ) then
          zcloud_water_fraction = yd_mwave_rad (i) % diag (imwave_tclw) / ztotal_cloud
        else
          zcloud_water_fraction = 1.0_JPRB
        endif
        if ( yd_mwave_rad (i) % diag (imwave_tcwv) < 15.0_JPRB &
          & .and. sum (yd_mwave_rad (i) % diag (imwave_tclw:imwave_swp)) > 0.01_JPRB &
          & .and. (zcloud_water_fraction < 0.5_JPRB ) ) then

          where( mwave_id(jsat) % chantype(1:inchan) == mwave_chan_imager) 
            yd_mwave_rad (i) % screen(1:inchan) = & 
            & ibset (yd_mwave_rad (i) % screen(1:inchan), mwave_cold_sector)
          endwhere
        endif

      endif

      ! "New cold sector bias" in winter from 37r3: model produces too much liquid cloud
      ! (unfortunately "old cold sector bias" (see above) is still there, in a 
      ! slightly different part of the cold sector!).
      ! The new bias is particularly dangerous where TCWV is very low because the 
      ! increments are negative and tend to go into temperature instead - up to 
      ! 5-10K in some places! Identified rather too broadly by simply TCWV < 8 kg m^-2 
      if (lscreen) then

        if ( yd_mwave_rad (i) % diag (imwave_tcwv) < 8.0_JPRB ) then

          where( mwave_id(jsat) % chantype(1:inchan) == mwave_chan_imager) 
            yd_mwave_rad (i) % screen(1:inchan) = & 
            & ibset (yd_mwave_rad (i) % screen(1:inchan), mwave_new_cold_sector)
          endwhere
        endif

      endif
      ! New screening of cold sector bias based on the fact that cold air outbreaks are quite unstable
      ! and that the model predicts to less supercooled liquid water there:
      ! LTS (= Theta_700hPa - Theta_Sfc) smaller than 12K and cwp/(cwp+iwp) smaller than 0.5

      if (lscreen) then

        ztotal_cloud = sum (yd_mwave_rad (i) % diag (imwave_tclw:imwave_tciw))
        if ( ztotal_cloud > 1.0E-12_JPRB ) then
          zcloud_water_fraction = yd_mwave_rad (i) % diag (imwave_tclw) / ztotal_cloud
        else
          zcloud_water_fraction = 1.0_JPRB
        endif
        if ( ( yd_mwave_rad (i) % diag (imwave_theta700) - yd_mwave_rad (i) % diag (imwave_thetasfc)) < 12.0_JPRB &
          & .and. (zcloud_water_fraction < 0.5_JPRB ) ) then

          where( mwave_id(jsat) % chantype(1:inchan) == mwave_chan_imager) 
            yd_mwave_rad (i) % screen(1:inchan) = & 
            & ibset (yd_mwave_rad (i) % screen(1:inchan), mwave_cold_sector)
          endwhere
        endif

      endif

      if (lscreen) then

        ! Calculate observation errors based on symmetric cloud model. These errors
        ! will be set in the FG traj and not changed thereafter, except in the
        ! passive monitoring case (see mwave_obsop)
        zmcprox = 0.5_JPRB * ( yd_mwave_rad (i) % cprox (imwave_p_obs) &
            &                + yd_mwave_rad (i) % cprox (imwave_p_sim) )

        do ich = 1, inchan
          ! Estimated obs error
          yd_mwave_rad (i) % oerr (ich) = mwave_error_model ( &
          & zmcprox, jsat, ich, yd_mwave_rad (i) % zenith, ldobs = .true.)
        enddo

      endif

    else

      ! Land 
      if( (i91 .ne. -1) .and. (i150 .ne. -1) ) then

      !* COMPUTE SCATTERING INDEX FROM FG: 91H - 150H
      yd_mwave_rad (i) % landsi (imwave_p_sim) = ( yd_mwave_rad (i) % fw (i91)  + zsafe_bias(i91)  ) - &
                                               & ( yd_mwave_rad (i) % fw (i150) + zsafe_bias(i150) )
      
        !* COMPUTE SCATTERING INDEX FROM OBSERVATIONS: 91H - 150H
        yd_mwave_rad (i) % landsi (imwave_p_obs) = yd_mwave_rad (i) % obs (i91) - yd_mwave_rad (i) % obs (i150) 

      endif

      if( any(btest(yd_mwave_rad (i) % screen(1:inchan), mwave_snow_assim)) ) then

        ! Possible snow: cloud retrievals and scatter indexes don't make sense. 
        ! We'll use a constant error as if clear-sky - AJGDB
        yd_mwave_rad (i) % cprox(imwave_p_obs) = 0.0_JPRB
        yd_mwave_rad (i) % cprox(imwave_p_sim) = 0.0_JPRB

      else

        if( mwave_id(jsat) % cprox_type_land == cprox_type_si ) then
          ! Scattering index drives the obs error model
          yd_mwave_rad (i) % cprox (imwave_p_sim) = yd_mwave_rad (i) % landsi (imwave_p_sim)
        yd_mwave_rad (i) % cprox (imwave_p_obs) = yd_mwave_rad (i) % landsi (imwave_p_obs)
        else
          yd_mwave_rad (i) % cprox(imwave_p_obs) = 0.0_JPRB
          yd_mwave_rad (i) % cprox(imwave_p_sim) = 0.0_JPRB
        endif

      endif

      if (lscreen) then

        zmcprox = 0.5_JPRB * ( yd_mwave_rad (i) % cprox (imwave_p_obs) &
          &                 + yd_mwave_rad (i) % cprox (imwave_p_sim) )

        !* SCREENING OUT EXCESSIVE SI
        if (rlimit_si /= 0.0_JPRB) then
          if ( zmcprox > rlimit_si ) then
             yd_mwave_rad (i) % screen(1:inchan) = ibset (yd_mwave_rad (i) % screen(1:inchan), mwave_excess_si)
          endif
        endif

        ! Calculate observation errors based on symmetric Scattering index. 
        do ich = 1, inchan
           ! Estimated obs error  
           yd_mwave_rad (i) % oerr (ich) = mwave_error_model ( &
                                         & zmcprox, jsat, ich, yd_mwave_rad (i) % zenith, ldobs = .true., ldland = .true.)         
        enddo

      endif !lscreen

    endif  ! NOT LAND

  endif   ! llprocess

enddo

if (lhook) call dr_hook ('MWAVE_OBSOP_TRAJ',1,zhook_handle) 

end subroutine mwave_obsop_traj
