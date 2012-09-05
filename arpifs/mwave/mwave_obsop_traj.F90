subroutine mwave_obsop_traj (kobs, klev, kmaxchannels, &  ! in    : dimensions       
                      & yd_mwave_rad )

!     4D-Var in clouds/precipitation for microwave radiances 

!     Observation operator tasks for trajectories only, performed 
!     when bias correction and simulated observation are available

!     Modifications: 
!     12-Aug-2010    Alan Geer  First version (moved from mwave_obsop)  
!     20-Apr-2011    Alan Geer  AMSU-A new error model

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_rad_type, mwave_id, mwave_serious, mwave_error_model, &
                  & mwave_excess_snow, cldbit_cloud, cldbit_rain, mwave_chan_trop, &
                  & mwave_chan_imager, mwave_cold_sector, mwave_new_cold_sector
use parmwave, only: nmwave_p, imwave_p_obs, imwave_p_sim, wn_snow_rt_problem, & 
                  & imwave_tcwv, imwave_tclw, imwave_tciw, imwave_swp  
use yomct0  , only: lscreen
use yomsats , only: msensor_amsua
use yomancs,  only: rmdi

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kobs, klev, kmaxchannels
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (:)

!* OTHER
integer (kind=jpim) :: i, inchan, ich, jsat, itest

real    (kind=jprb), dimension (kmaxchannels)      :: zsafe_bias
real    (kind=jprb) :: zd37_clr, zdtb_cld_obs, zdtb_cld_fw
real    (kind=jprb) :: zmcprox

real(kind=jprb) :: zlwp
logical         :: llcloud, ll37_obs, llwp_obs, ll37_fg, llwp_fg 
integer (kind=jpim) :: itbcloud 
real    (kind=jprb) :: ztotal_cloud, zcloud_water_fraction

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
 
    ! Perform simple cloud and rain tests on the brightness temperatures
    llcloud = mwave_cloud(inchan, yd_mwave_rad (i) % obs (1:inchan), &
      & yd_mwave_rad (i) % zenith, mwave_id(jsat) % sensid, zlwp, ll37_obs, llwp_obs, .true.) 
    llcloud = mwave_cloud(inchan, yd_mwave_rad (i) % fw  (1:inchan) + zsafe_bias(1:inchan), &
      & yd_mwave_rad (i) % zenith, mwave_id(jsat) % sensid, zlwp, ll37_fg,  llwp_fg,  .true.) 

    ! Pack a bitfield with the test results (see yommwave.F90)
    itbcloud = 0
    if(llwp_obs) itbcloud = ibset(itbcloud,cldbit_cloud) 
    if(llwp_fg ) itbcloud = ibset(itbcloud,cldbit_cloud + 1) 
    if(ll37_obs) itbcloud = ibset(itbcloud,cldbit_rain) 
    if(ll37_fg ) itbcloud = ibset(itbcloud,cldbit_rain + 1) 
    yd_mwave_rad (i) % tbcloud = itbcloud

    ! Derive cloud proxies from TB 
    if( mwave_id(jsat) % sensid == msensor_amsua) then 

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

    else

      ! --- Microwave imagers ---
      ! Calculate normalised polarisation differences (e.g. Petty 1994, Meteor. Atm. Phy.)
      ! Bias correction is to the model in this instance, in case of erroneous offsets 
      ! between channels, but anyway a 2K bias doesn't matter in up to 80K signal.
      zd37_clr = yd_mwave_rad (i) % clr(mwave_id(jsat) % i37v) &
             & - yd_mwave_rad (i) % clr(mwave_id(jsat) % i37h)
      if ( zd37_clr > 0.0_JPRB) then

        if(lscreen) then
          ! First trajectory - can calculate only here when all obs channels available
          yd_mwave_rad (i) % cprox (imwave_p_obs) = 1.0_JPRB - ( 1.0_JPRB / zd37_clr ) * ( &
            &   yd_mwave_rad (i) % obs  (mwave_id(jsat) % i37v)  &
            & - yd_mwave_rad (i) % obs  (mwave_id(jsat) % i37h) )
             
            ! AJGDB for the future - it would be much better to bias correct first, so as to 
            ! be consistent with modelled P37. For example, AMSR-E has big v/h biases.  
            !&   yd_mwave_rad (i) % obs  (mwave_id(jsat) % i37v) - zsafe_bias (mwave_id(jsat) % i37v)  &
            !& - yd_mwave_rad (i) % obs  (mwave_id(jsat) % i37h) + zsafe_bias (mwave_id(jsat) % i37h) ) 

        endif

        yd_mwave_rad (i) % cprox (imwave_p_sim) = 1.0_JPRB - ( 1.0_JPRB / zd37_clr ) * ( &
          &   yd_mwave_rad (i) % fw   (mwave_id(jsat) % i37v)  &
          & - yd_mwave_rad (i) % fw   (mwave_id(jsat) % i37h) ) 

      else
        yd_mwave_rad (i) % cprox (1:nmwave_p) = 0.0_JPRB ! Pretend it's clear.
      endif

    endif

    ! Excess snow-scattering screening, screen at higher frequencies. 
    do ich = 1, inchan
      if(     (mwave_id(jsat) % rcwn    (ich) >  wn_snow_rt_problem  &
       & .and. mwave_id(jsat) % chantype(ich) == mwave_chan_imager)  &
       & .or.  mwave_id(jsat) % chantype(ich) == mwave_chan_trop    ) then 

        if( mwave_id(jsat) % sensid == msensor_amsua) then 

          ! AMSU-A  
          if (mwave_id(jsat) % chantype(ich) == mwave_chan_imager) then
            ! Use channel 5 to indicate scattering areas in the case of imager channels
            itest = 5
          else
            ! Otherwise apply the test to the same channel.
            itest = ich
          endif

          zdtb_cld_obs = yd_mwave_rad (i) % obs (itest) - zsafe_bias(itest) - yd_mwave_rad (i) % clr (itest)
          zdtb_cld_fw  = yd_mwave_rad (i) % fw  (itest)                     - yd_mwave_rad (i) % clr (itest)
          if (zdtb_cld_obs < -0.5_JPRB .or. zdtb_cld_fw < -0.5_JPRB) then
            yd_mwave_rad (i) % screen(ich) = ibset (yd_mwave_rad (i) % screen(ich), mwave_excess_snow)
          endif

        else

          ! Imagers - identify heavy cloud & precip regions 
          ! See Tech. Memo. 620, Sec. 2.6
          if ( max( yd_mwave_rad (i) % cprox (imwave_p_obs), &
              &     yd_mwave_rad (i) % cprox (imwave_p_sim)) > 0.2_JPRB) then
            yd_mwave_rad (i) % screen(ich) = ibset (yd_mwave_rad (i) % screen(ich), mwave_excess_snow)
          endif

        endif
      endif
    enddo

    ! Avoid cold sectors in winter - model just can't produce enough liquid cloud
    ! See Tech. Memo. 620, section 2.6
    ! Identified by (i)   TCWV < 15 kg m^-2 (ii) CWF < 0.5 
    !               (iii) Total hydrometeors > 0.01 kg m^-2
    ! Do only in screening, to avoid "contaminating" huge numbers of obs
    if (lscreen) then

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

  endif
enddo

if (lhook) call dr_hook ('MWAVE_OBSOP_TRAJ',1,zhook_handle) 

end subroutine mwave_obsop_traj
