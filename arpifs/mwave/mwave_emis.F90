subroutine mwave_emis (kobs, klev, kmaxchannels, &     ! in    : dimensions       
                     & yd_mwave_phys_fw, yd_mwave_rad) ! in/out2 d/3d fields, FW

!**** Observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call RTTOV-interface of observation operator

!     MWAVE_EMIS is called from MWAVE_SCREEN (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!     21-Nov-2007     A. Geer   RTTOV9 compatible
!     16-Apr-2008    Alan Geer  Extension to multiple sensors
!     23-Sep-2008    Alan Geer  Initialisations now done in ec_phys; code is now
!                               diffable with ad and tl versions.
!     09 Mar  2009    W. Bell   Add azimuth angles for windsat-like sensors
!     10-Jun-2009    Alan Geer  Per-channel status flag; normalised polarisation 
!                               difference calculated at 19 and 37 GHz.
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     11-Aug-2010    Alan Geer  Revised observation & profile indexing
!     01-Feb-2013    F.Baordo  New emis implementation within rttov_scatt
!**** MODULES      

!* KIND     
use parkind1,   only: jpim, jprb
use yomhook ,   only: lhook, dr_hook

!* IFS
use yommwave,   only: mwave_phys_type, mwave_rad_type, mwave_id,              &
                    & mwave_land,                                             &
                    & mwave_serious, mwave_chan_imager, mwave_em_ret_failure, &
                    & i50h, i150h, i183pm7, i183pm3, i183pm1,                 &
                    & i19h, i19v, i22v, i37h, i37v, i91v, i91h, emis_limit
use parmwave,   only: rmissing_angle, imwave_cfrac, rmwave_no_emis 
use yomcoctp,   only : nssmi
use yomcst  ,   only: rg
use yomsats,    only: msensor_windsat, msensor_ssmis
use yomancs,    only: rmdi
use varbc_eval, only: varbc_bias
use varbc_pred, only: jpmxnpred, varbc_pred_rad

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kobs, klev, kmaxchannels
type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kobs)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (kobs)

!* OTHER
integer (kind=jpim) :: iprof, inproc, inrt, i, inchan, ich, jsat, irt
integer (kind=jpim), dimension (kobs) :: jprof, jrt

real    (kind=jprb), dimension (kobs,klev+1) :: zphys_ph_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_rain_fw, zphys_snow_fw, zphys_crain_fw, zphys_csnow_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_cwc_fw, zphys_cic_fw , zphys_cc_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_p_fw, zphys_t_fw, zphys_z_fw, zphys_q_fw
real    (kind=jprb), dimension (kobs)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kobs)        :: zphys_lsm, zphys_sim, zphys_tsfc_fw, zphys_lat, zphys_elevation
real    (kind=jprb), dimension (kobs)        :: zrad_zen, zrad_azi

real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_fw
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_clr
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_bias
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_obs
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_ee_out
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_ee_ret
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_ee_in
real    (kind=jprb), dimension (kobs)              :: zcfrac_fw

! Varbc stuff
integer (kind=jpim), dimension (kobs)              :: icount
real    (kind=jprb), dimension (kobs)              :: znv, zsolzenang, zsolhour
integer (kind=jpim), dimension (kobs,kmaxchannels) :: ixvarbc
real    (kind=jprb), dimension (0:jpmxnpred,kobs)  :: zxpred
integer (kind=jpim)                                :: iscanpos(1)
real    (kind=jprb)                                :: zzeang(1), znvang(1)

logical :: llprocess
logical            , dimension (kobs,kmaxchannels) :: llret_em

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "mwave_diags.intfb.h"
#include "mwave_flux_to_mmr.intfb.h"
#include "mwave_cpfrac.intfb.h"
#include "hsatang.intfb.h"

if (lhook) call dr_hook ('MWAVE_EMIS',0,zhook_handle)

llret_em(:,:) = .false.

! Assume only one sensor per call
jsat = yd_mwave_rad (1) % isat 
inchan = mwave_id (jsat) % nchannels 

! Preparations
do i = 1, kobs

  !* Calculate condensate paths 
  call mwave_diags (       &
   & klev,                 &  ! in  : dimensions   
   & jsat,                 &  ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i), &  ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag) ! inout: diagnostics array

  !* Calculate cloud / precip fraction
  call mwave_cpfrac (            &
   & klev,                       &  ! in  : dimensions   
   & jsat,                       &  ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i),       &  ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag (imwave_cfrac)) ! out: cloud / precip fraction
      
  !* Get zenith (if not already known) and nadir viewing angles
  iscanpos = yd_mwave_rad (i) % scanpos
  call hsatang( 1, 1, 0, mwave_id(jsat) % satseries, nssmi, &
    & mwave_id(jsat) % satgrp, znvang, zzeang, iscanpos)

  if ( yd_mwave_rad (i) % zenith == rmissing_angle ) then 
    yd_mwave_rad (i) % zenith = zzeang(1) ! Not in ODB for SSM/I, SSMIS, AMSR-E
  endif

  yd_mwave_rad (i) % nvang = znvang(1)

enddo

inproc = 0
inrt   = 0

! Perform VarBC bias correction 

! Fill arrays for varbc
do i = 1, kobs

  icount(i)            = inchan
  ixvarbc(i,1:inchan)  = yd_mwave_rad (i) % varbc_ix (1:inchan)
  znv(i)               = yd_mwave_rad (i) % nvang
  zsolzenang(i)        = RMDI                                       ! not needed for all-sky yet
  zsolhour(i)          = mod( yd_mwave_rad (i) % obtime / 10000 &
                    & + mod( yd_mwave_rad (i) % obtime / 100, 100) / 60.0_jprb &
                    & + yd_mwave_rad (i) % lon / 15.0_jprb + 24.0_jprb, 24.0_jprb) 
  zphys_p_fw(i,1:klev) = yd_mwave_phys_fw (i) % p (1:klev) ! ugly to copy but F90 leaves no choice?
  zphys_z_fw(i,1:klev) = yd_mwave_phys_fw (i) % z (1:klev)
  zphys_q_fw(i,1:klev) = yd_mwave_phys_fw (i) % q (1:klev)
  zphys_lsm(i)         = yd_mwave_phys_fw (i) % lsm
  zphys_sim(i)         = yd_mwave_phys_fw (i) % sim
  zphys_tsfc_fw(i)     = yd_mwave_phys_fw (i) % tsk
  zphys_u10_fw(i)      = yd_mwave_phys_fw (i) % u10
  zphys_v10_fw(i)      = yd_mwave_phys_fw (i) % v10

enddo

! VarBC predictor computations  
call varbc_pred_rad (kobs, kobs, maxval(icount), icount, ixvarbc(:,1:maxval(icount)), &
& zphys_p_fw, zphys_z_fw, zphys_q_fw, zphys_lsm, &
& zphys_sim, zphys_tsfc_fw, zphys_u10_fw, zphys_v10_fw, &
& znv, zsolzenang, zsolhour, &
& klev, jpmxnpred, zxpred, ldstats=.false.)

! VarBC bias computation 
call varbc_bias (ixvarbc(:,1:maxval(icount)), maxval(icount), icount, kobs, kobs, &
& jpmxnpred, zxpred, zrad_bias(:,1:maxval(icount)))

! Store bias 
do i = 1, kobs
  do ich = 1, inchan
    ! Make bias safe for use in following computations (remove RMDIs)
    if ( zrad_bias (i,ich) == RMDI ) zrad_bias (i,ich) = 0.0_JPRB
    yd_mwave_rad (i) % bias (ich) = zrad_bias (i,ich)
  enddo
enddo

! COMPUTE EMISSIVITY RETRIEVAL
do i = 1, kobs

  if( yd_mwave_rad (i) % isat /= jsat ) cycle 

  !* Process any profile over land with at least one channel with no serious errors
  llprocess = .false.

  do ich = 1, inchan

    if ( ( .not. mwave_serious(yd_mwave_rad (i) % screen(ich)) ) .and. &
      &   ( btest(yd_mwave_rad (i) % screen(1), mwave_land)     ) ) then 
      llprocess = .true.
      exit
    endif

  enddo

  if (llprocess) then 

    inproc = inproc + 1
    jprof (inproc) = i
    
    inrt = inrt + 1
    jrt(inproc) = inrt

    zphys_p_fw    (inrt,1:klev)   = yd_mwave_phys_fw (i) % p   (1:klev)
    zphys_ph_fw   (inrt,1:klev+1) = yd_mwave_phys_fw (i) % ph  (1:klev+1)
    zphys_t_fw    (inrt,1:klev)   = yd_mwave_phys_fw (i) % t   (1:klev) 
    zphys_z_fw    (inrt,1:klev)   = yd_mwave_phys_fw (i) % z   (1:klev) 
    zphys_q_fw    (inrt,1:klev)   = yd_mwave_phys_fw (i) % q   (1:klev) 

    zphys_cwc_fw  (inrt,1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev) 
    zphys_cic_fw  (inrt,1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev) 
    zphys_cc_fw   (inrt,1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)

    ! Convert to kg/kg - no fluxes in RTTOV-SCATT now
    call mwave_flux_to_mmr(klev, jsat, ldrain=.true., pflux_fw=yd_mwave_phys_fw(i) % rfl, &
      & pcont_fw=zphys_rain_fw  (inrt,1:klev), ppres_fw=yd_mwave_phys_fw(i) % p, &
      & ptemp_fw=yd_mwave_phys_fw(i) % t )

    call mwave_flux_to_mmr(klev, jsat, ldrain=.true., pflux_fw=yd_mwave_phys_fw(i) % crfl, &
      & pcont_fw=zphys_crain_fw (inrt,1:klev), ppres_fw=yd_mwave_phys_fw(i) % p, &
      & ptemp_fw=yd_mwave_phys_fw(i) % t )

    call mwave_flux_to_mmr(klev, jsat, ldrain=.false., pflux_fw=yd_mwave_phys_fw(i) % sfl, &
      & pcont_fw=zphys_snow_fw (inrt,1:klev),  ppres_fw=yd_mwave_phys_fw(i) % p, &
      & ptemp_fw=yd_mwave_phys_fw(i) % t )

    call mwave_flux_to_mmr(klev, jsat, ldrain=.false., pflux_fw=yd_mwave_phys_fw(i) % csfl, &
      & pcont_fw=zphys_csnow_fw (inrt,1:klev), ppres_fw=yd_mwave_phys_fw(i) % p, & 
      & ptemp_fw=yd_mwave_phys_fw(i) % t )

    zphys_t2m_fw  (inrt) = yd_mwave_phys_fw (i) % t2m
    zphys_q2m_fw  (inrt) = yd_mwave_phys_fw (i) % q2m
    zphys_u10_fw  (inrt) = yd_mwave_phys_fw (i) % u10
    zphys_v10_fw  (inrt) = yd_mwave_phys_fw (i) % v10
    zphys_tsfc_fw (inrt) = yd_mwave_phys_fw (i) % tsk 

    zphys_lsm     (inrt) = yd_mwave_phys_fw (i) % lsm
    zphys_sim     (inrt) = yd_mwave_phys_fw (i) % sim
    zphys_elevation (inrt) = yd_mwave_phys_fw (i) % orog / rg ! convert to metres

    zcfrac_fw (inrt) = yd_mwave_rad (i) % diag (imwave_cfrac)
    zrad_zen  (inrt) = yd_mwave_rad (i) % zenith

    zphys_lat (inrt) = yd_mwave_rad (i) % lat 

    if ( yd_mwave_rad (i) % azimuth /= rmissing_angle .and. &
      &  mwave_id(jsat) % sensid == msensor_windsat ) then 
        ! Windsat requires azimuth angle for emissivity calculation
        zrad_azi (inrt) = yd_mwave_rad (i) % azimuth
    else
        ! Set azimuth angle to RMDI to trigger FASTEM-2 behaviour, i.e.
        ! no azimuth dependence.
        zrad_azi (inrt) = rmdi 
    endif

    zrad_ee_in (inrt,1:inchan) = rmwave_no_emis

    !* set observation and channel for emissivity retrieval over land
    do ich = 1, inchan

      ! Window channels
      if ( ( .not. mwave_serious(yd_mwave_rad (i) % screen(ich)) )   .and. &
          & ( mwave_id(jsat) % chantype(ich) == mwave_chan_imager ) ) then

        ! add bias correction        
        zrad_obs (inrt,ich) = yd_mwave_rad (i) % obs (ich) - yd_mwave_rad (i) % bias (ich)

        llret_em (inrt,ich) = .true.
      
      endif

    enddo  ! Channels

  endif  ! llprocess

enddo   ! Obs                       

if (inrt > 0) then

  !* CALL RTTOV-SCATT
  call mwave_emis_rttov (klev, inrt,   &  ! in: levels, profiles
    &  inchan                           , &  ! in: channels
    &  jsat                             , &  ! in: satellite/sensor index
    &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
    &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
    &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
    &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
    &  zphys_rain_fw (1:inrt,:)       , &  ! in: rain (large-scale) 
    &  zphys_snow_fw (1:inrt,:)       , &  ! in: snow 
    &  zphys_crain_fw(1:inrt,:)       , &  ! in: rain (convective) 
    &  zphys_csnow_fw(1:inrt,:)       , &  ! in: snow 
    &  zphys_cwc_fw  (1:inrt,:)       , &  ! in: cloud water content 
    &  zphys_cic_fw  (1:inrt,:)       , &  ! in: cloud ice content 
    &  zphys_cc_fw   (1:inrt,:)       , &  ! in: cloud coverage    
    &  zphys_t2m_fw  (1:inrt)         , &  ! in: 2m-temperature
    &  zphys_q2m_fw  (1:inrt)         , &  ! in: 2m-spec. humdity                            
    &  zphys_u10_fw  (1:inrt)         , &  ! in: 10m-u windspeed
    &  zphys_v10_fw  (1:inrt)         , &  ! in: 10m-v windspeed
    &  zphys_tsfc_fw (1:inrt)         , &  ! in: skin temperature
    &  zcfrac_fw     (1:inrt)         , &  ! in: cloud frac 
    &  zphys_lsm     (1:inrt)         , &  ! in: land fraction
    &  zphys_lat     (1:inrt)         , &  ! in: latitude (degrees)
    &  zphys_elevation (1:inrt)       , &  ! in: surface elevation (m)
    &  zrad_zen      (1:inrt)         , &  ! in: satellite zenith angle
    &  zrad_azi      (1:inrt)         , &  ! in: satellite azimuth angle
    &  zrad_obs      (1:inrt,1:inchan), &  ! in: observation
    &  llret_em      (1:inrt,1:inchan), &  ! in: profiles and channels where emissivity retrieval must be computed
    &  zrad_ee_in    (1:inrt,1:inchan), &  ! in: rttov emissivity in
    &  zrad_ee_out   (1:inrt,1:inchan), &  ! out: rttov emissivity out 
    &  zrad_ee_ret   (1:inrt,1:inchan), &  ! out: Emissivity retrieved over land 
    &  zrad_tb_fw    (1:inrt,1:inchan), &  ! out: TB's
    &  zrad_tb_clr   (1:inrt,1:inchan))    ! out: TB's assuming clear sky (forward only)

  do iprof = 1, inproc
    
    i   = jprof (iprof)
    irt = jrt   (iprof) 
    
    yd_mwave_rad (i) % emis_rtout (1:inchan) = zrad_ee_out (irt,1:inchan)
    yd_mwave_rad (i) % emis_rtin  (1:inchan) = zrad_ee_in  (irt,1:inchan)
    
    ! STORE emissivity retrieved over land
    do ich = 1, inchan

      if ( llret_em(irt,ich) ) then
            yd_mwave_rad (i) % emis_rtret (ich) = zrad_ee_ret (irt,ich)              
      else
            yd_mwave_rad (i) % emis_rtret (ich) = RMDI              
      endif

    enddo

    ! ASSING EMISSIVITY EMIS_RET TO EMIS_IN ACCORDING TO SENSOR/CHANNEL 
    ! where EMIS RET WAS POSSIBLE:
    !     yd_mwave_rad (i) % emis_rtin(ch) = yd_mwave_rad (i) % emis_rtret(chret)
    ! OTHERWISE FLAG AS EMIS RET FAILURE:
    !     yd_mwave_rad (i) % screen (ch) = ibset (yd_mwave_rad (i) % screen(ch), mwave_em_ret_failure)

    !* SSMIS
    if ( mwave_id(jsat) % sensid == msensor_ssmis) then

      !* assign 91H (Ch18) to humidity sounding channels (9-11)
      ! emis_limit used to avoid bad retrievals due to cloud contamination at 91h (emis_limit = 0.3_JPRB)
      if ( ( (yd_mwave_rad (i) % emis_rtret (i91h) > emis_limit) .and. &
            & (yd_mwave_rad (i) % emis_rtret (i91h) < 1.0_JPRB  ) ) ) then

            yd_mwave_rad (i) % emis_rtin (i183pm7) = yd_mwave_rad (i) % emis_rtret (i91h)
            yd_mwave_rad (i) % emis_rtin (i183pm3) = yd_mwave_rad (i) % emis_rtret (i91h)
            yd_mwave_rad (i) % emis_rtin (i183pm1) = yd_mwave_rad (i) % emis_rtret (i91h)

      else          
            yd_mwave_rad (i) % screen (i183pm7) = ibset (yd_mwave_rad (i) % screen(i183pm7), mwave_em_ret_failure)
            yd_mwave_rad (i) % screen (i183pm3) = ibset (yd_mwave_rad (i) % screen(i183pm3), mwave_em_ret_failure)
            yd_mwave_rad (i) % screen (i183pm1) = ibset (yd_mwave_rad (i) % screen(i183pm1), mwave_em_ret_failure)

      endif

      !* assign 50.3H (Ch1) to temperature soundings (2-7) and upper atmospheric channels (19-24)
      if ( ( (yd_mwave_rad (i) % emis_rtret (i50h) > 0.01_JPRB) .and. &
            & (yd_mwave_rad (i) % emis_rtret (i50h) < 1.0_JPRB ) ) ) then

            yd_mwave_rad (i) % emis_rtin (2:7)       = yd_mwave_rad (i) % emis_rtret (i50h)
            yd_mwave_rad (i) % emis_rtin (19:inchan) = yd_mwave_rad (i) % emis_rtret (i50h)

      else

            yd_mwave_rad (i) % screen (2:7)       = ibset (yd_mwave_rad (i) % screen(2:7), mwave_em_ret_failure)
            yd_mwave_rad (i) % screen (19:inchan) = ibset (yd_mwave_rad (i) % screen(19:inchan), mwave_em_ret_failure)

      endif
      
      !* assign 91H (Ch18) TO 150H (ch8)
      if ( ( (yd_mwave_rad (i) % emis_rtret (i91h) > emis_limit) .and. &
            & (yd_mwave_rad (i) % emis_rtret (i91h) < 1.0_JPRB) ) ) then

            yd_mwave_rad (i) % emis_rtin (i150h) = yd_mwave_rad (i) % emis_rtret (i91h)        

      else
          
            yd_mwave_rad (i) % screen (i150h) = ibset (yd_mwave_rad (i) % screen(i150h), mwave_em_ret_failure)
        
      endif

      !* assign 37H (Ch15) TO 91H (ch18) AND 50H (ch 1)
      if ( ( (yd_mwave_rad (i) % emis_rtret (i37h) > 0.01_JPRB) .and. &
            & (yd_mwave_rad (i) % emis_rtret (i37h) < 1.0_JPRB ) ) ) then

            yd_mwave_rad (i) % emis_rtin (i91h) = yd_mwave_rad (i) % emis_rtret (i37h)
            yd_mwave_rad (i) % emis_rtin (i50h) = yd_mwave_rad (i) % emis_rtret (i37h)

      else

            yd_mwave_rad (i) % screen (i91h) = ibset (yd_mwave_rad (i) % screen(i91h), mwave_em_ret_failure)
            yd_mwave_rad (i) % screen (i50h) = ibset (yd_mwave_rad (i) % screen(i50h), mwave_em_ret_failure)

      endif

      !* assign 37V (Ch16) TO 91V (ch17)       
      if ( ( (yd_mwave_rad (i) % emis_rtret (i37v) > 0.01_JPRB) .and. &
            & (yd_mwave_rad (i) % emis_rtret (i37v) < 1.0_JPRB ) ) ) then

            yd_mwave_rad (i) % emis_rtin (i91v) = yd_mwave_rad (i) % emis_rtret (i37v)

      else

            yd_mwave_rad (i) % screen (i91v) = ibset (yd_mwave_rad (i) % screen(i91v), mwave_em_ret_failure)

      endif

      !* assign 19H (Ch12) TO 37H (ch15)
      if ( ( (yd_mwave_rad (i) % emis_rtret (i19h) > 0.01_JPRB) .and. &
            & (yd_mwave_rad (i) % emis_rtret (i19h) < 1.0_JPRB ) ) ) then

            yd_mwave_rad (i) % emis_rtin (i37h) = yd_mwave_rad (i) % emis_rtret (i19h)

      else

            yd_mwave_rad (i) % screen (i37h) = ibset (yd_mwave_rad (i) % screen(i37h), mwave_em_ret_failure)

      endif

      !* assign 19V (Ch13) TO 37V (ch16) and 22v (ch 14)
      if ( ( (yd_mwave_rad (i) % emis_rtret (i19v) > 0.01_JPRB) .and. &
            & (yd_mwave_rad (i) % emis_rtret (i19v) < 1.0_JPRB ) ) ) then

            yd_mwave_rad (i) % emis_rtin (i37v) = yd_mwave_rad (i) % emis_rtret (i19v)
            yd_mwave_rad (i) % emis_rtin (i22v) = yd_mwave_rad (i) % emis_rtret (i19v)

      else

            yd_mwave_rad (i) % screen (i37v) = ibset (yd_mwave_rad (i) % screen(i37v), mwave_em_ret_failure)
            yd_mwave_rad (i) % screen (i22v) = ibset (yd_mwave_rad (i) % screen(i22v), mwave_em_ret_failure)

      endif

      !* 19v and 19h have been used for emissivity retrieval so a FG departure should not be computed
      yd_mwave_rad (i) % screen (i19v) = ibset (yd_mwave_rad (i) % screen(i19v), mwave_em_ret_failure)
      yd_mwave_rad (i) % screen (i19h) = ibset (yd_mwave_rad (i) % screen(i19h), mwave_em_ret_failure)

    endif ! SATELLITE TYPE

  enddo  ! iprof

endif    ! inrt


if (lhook) call dr_hook ('MWAVE_EMIS',1,zhook_handle) 

end subroutine mwave_emis
