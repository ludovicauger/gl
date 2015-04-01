subroutine mwave_obsop (kobs, klev, kmaxchannels, &  ! in    : dimensions       
                      & yd_mwave_phys_fw, yd_mwave_rad)  ! in/out: 2d/3d fields, FW/TL

!**** Observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call RTTOV-interface of observation operator

!     MWAVE_OBSOP is called from CALLPAR (ifs/phys_ec)

!     In normal incremental 4D-Var, this will happen once in each of:
!       1) Screening trajectory (full resolution)
!       2) First minimisation (reduced resolution)
!       3) Second outer loop (full resolution)
!       4) Second minimsation (reduced resolution)
!       -) Possible additional outer loops
!       -) Possible additional minimsations
!       5) Analysis trajectory (full resolution)

!     See Tech. Memos. 618, 619 and 620 for documentation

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
!     07-Apr-2010    Alan Geer  Cloud / precip fraction consistent with physics 
!     15-Apr-2010    Alan Geer  Revised snow quality check based on P37  
!     21-Sep-2010    Alan Geer  All-sky AMSU-A
!     20-Apr-2011    Alan Geer  Rescale snow only for AMSU-A 
!     02-Jun-2011    Alan Geer  Runs in obs space (HOP) rather than model (CALLPAR)
!     13-Dec-2012    Alan Geer  Use mass mixing ratio; remove snow rescaling
!     01-Feb-2013    F. Baordo obs over land passive + store rttov emis out
!     10-Feb-2014    Alan Geer  Optional M. Kazumori azimuth scheme
!     01-Nov-2012    Alan Geer  Compute weighting function peak for EnKF localisation

!**** MODULES      

!* KIND     
use parkind1,   only: jpim, jprb
use yomhook ,   only: lhook, dr_hook

!* IFS
use yommwave,   only: mwave_phys_type, mwave_rad_type, mwave_id, &
                    & mwave_negative_q, nica_number, &
                    & mwave_land, mwave_ocean, mwave_coast, mwave_contaminated,&
                    & mwave_serious, ldrevised_azimuth
use parmwave,   only: rmissing_angle, imwave_cfrac, rmostly_ocean, rmostly_land
use yomcst  ,   only: rg
use yomct0  ,   only: lifstraj
use yomancs,    only: rmdi
use yomvar,     only: lvarbc, lrepro4dvar
use varbc_eval, only: varbc_bias, varbc_hist
use varbc_pred, only: jpmxnpred, varbc_pred_rad, varbc_accum_stats
use yomcoctp,   only: nssmi

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kobs, klev, kmaxchannels
type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kobs)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (kobs)

!* OTHER
integer (kind=jpim) :: iprof, inproc, inrt, i, inchan, ich, jsat, jduplicate, irt
integer (kind=jpim) :: iduplicate
integer (kind=jpim), dimension (kobs) :: jprof, jrt

real    (kind=jprb), dimension (kobs,klev+1) :: zphys_ph_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_rain_fw, zphys_snow_fw, zphys_crain_fw, zphys_csnow_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_cwc_fw, zphys_cic_fw, zphys_cc_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_p_fw, zphys_t_fw, zphys_z_fw, zphys_q_fw
real    (kind=jprb), dimension (kobs)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kobs)        :: zphys_lsm, zphys_sim, zphys_tsfc_fw, zphys_lat, zphys_elevation
real    (kind=jprb), dimension (kobs)        :: zrad_zen, zrad_azi

real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_fw
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_clr
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_ee_fw
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_ee_out
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tausfc_clr
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_bias

real    (kind=jprb), dimension (kobs)              :: zcfrac_fw

! Varbc stuff
integer (kind=jpim), dimension (kobs)              :: icount
real    (kind=jprb), dimension (kobs)              :: znv, zsolzenang, zsolhour
integer (kind=jpim), dimension (kobs,kmaxchannels) :: ixvarbc
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zomf
real    (kind=jprb), dimension (0:jpmxnpred,kobs)  :: zxpred
integer (kind=jpim)                                :: iscanpos(1)
real    (kind=jprb)                                :: zzeang(1), znvang(1)

logical :: llprocess
logical :: llrtsim

integer (kind=jpim), dimension (kmaxchannels) :: ichanid
integer (kind=jpim), dimension (kmaxchannels,2) :: ipeakl
real    (kind=jprb), dimension (kmaxchannels,2) :: zpeakp
real    (kind=jprb), dimension (kobs,kmaxchannels,klev+1) :: ztau

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
!#include "mwave_obsop_rttov.intfb.h"
#include "mwave_diags.intfb.h"
#include "mwave_cpfrac.intfb.h"
#include "mwave_flux_to_mmr.intfb.h"
#include "hsatang.intfb.h"
#include "mwave_obsop_traj.intfb.h"
#include "jacobian_peak.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP',0,zhook_handle)

ichanid(:) = 0 ! AJGDB Gotcha k__chanid in jacobian_peak.F90 does nothing more than reject channels!

! Assume only one sensor per call
jsat = yd_mwave_rad (1) % isat 
inchan = mwave_id (jsat) % nchannels 

! Preparations
do i = 1, kobs

  !* Re-check land-sea contamination (resolution dependent) and for negative q after screening
  if ( mwave_id(jsat) % obs_over_land) then
  
    where ( ( yd_mwave_phys_fw (i) % lsm > rmostly_ocean ) .AND. ( btest(yd_mwave_rad (i) % screen(:), mwave_ocean) ) ) &
      & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_coast)


    where ( ( yd_mwave_phys_fw (i) % lsm <= rmostly_land ) .AND. ( btest(yd_mwave_rad (i) % screen(:), mwave_land) ) ) &
      & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_coast)
  
  else

    ! obs over land not active - "mwave_coast" applies to both coast and land surfaces and means the data are rejected
    if (yd_mwave_phys_fw (i) % lsm > rmostly_ocean) &
        & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_coast)

  endif

  if (any (yd_mwave_phys_fw (i) % q (1:klev) < 0.0_JPRB)) &
    & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_negative_q)

  !* Calculate condensate paths 
  call mwave_diags ( &
   & klev,                       &  ! in  : dimensions   
   & jsat,            &  ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i),       &  ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag)       ! inout: diagnostics array

  !* Calculate cloud / precip fraction
  call mwave_cpfrac ( &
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

do i = 1, kobs

  !* Process any profile with at least one channel with no serious errors
  llprocess = .false.
  do ich = 1, inchan
    if ( .not. mwave_serious(yd_mwave_rad (i) % screen(ich)) ) then 
      llprocess = .true.
      exit
    endif
  enddo
  if (llprocess) then 

    inproc = inproc + 1
    jprof (inproc) = i
    
    ! avoid simulating the same grid point more than once, if we don't need to
    llrtsim = .true.
    do jduplicate = 1, inproc-1  
      iduplicate = jprof(jduplicate)     

      if (     (yd_mwave_rad (iduplicate) % jrof == yd_mwave_rad (i) % jrof) &
        & .and. (yd_mwave_rad (iduplicate) % proc == yd_mwave_rad (i) % proc) ) then
        if( (.not. lrepro4dvar) .and. (mwave_id(jsat) % lgridpoint  .or. &
          &  abs(zrad_zen(jrt(jduplicate)) - yd_mwave_rad (i) % zenith) < 0.2_JPRB) ) then

          llrtsim = .false. 
          exit

        endif
      endif
    enddo                          
    if(llrtsim) then
  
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

      if ( yd_mwave_rad (i) % azimuth /= rmissing_angle .and. ldrevised_azimuth) then 
        zrad_azi (inrt) = yd_mwave_rad (i) % azimuth
      else
        ! Set azimuth angle to RMDI to trigger FASTEM-2 behaviour, i.e.
        ! no azimuth dependence.
        zrad_azi (inrt) = rmdi 
      endif

      zrad_ee_fw (inrt,1:inchan) = yd_mwave_rad (i) % emis_rtin (1:inchan)

    else

      ! This observation will not be explicitly simulated but will
      ! use R/T output from another observation at same grid point
      jrt(inproc) = jrt(jduplicate)

      ! But watch out for big variations in emissivity (e.g. at land/sea/ice boundaries)
      do ich = 1, inchan
        if (abs(zrad_ee_fw (jrt(inproc),ich) - yd_mwave_rad (i) % emis_rtin (ich)) > 0.05_JPRB) &
          & yd_mwave_rad (i) % screen (ich) = ibset (yd_mwave_rad (i) % screen (ich), mwave_contaminated)
      enddo

    endif
  endif
enddo                          

if (inrt > 0) then

  !* RTTOV-SCATT
  call mwave_obsop_rttov (klev, inrt,   &  ! in: levels, profiles
    &  inchan                           , &  ! in: channels
    &  jsat                             , &  ! in: satellite/sensor index
    &  nica_number                    , &  ! in: number of independent columns (normally 1 => no ICA)
    &  ldrevised_azimuth              , &  ! in: new RWD ocean emis scheme
    &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
    &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
    &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
    &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
    &  zphys_rain_fw  (1:inrt,:)       , &  ! in: rain mmr
    &  zphys_snow_fw  (1:inrt,:)       , &  ! in: snow mmr
    &  zphys_crain_fw (1:inrt,:)       , &  ! in: rain mmr (covnective)
    &  zphys_csnow_fw (1:inrt,:)       , &  ! in: snow mmr (convective)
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
    &  zrad_ee_fw    (1:inrt,1:inchan), &  ! inout: emissivity
    &  zrad_ee_out   (1:inrt,1:inchan), &  ! out: rttov emis out
    &  zrad_tausfc_clr (1:inrt,1:inchan), & ! out: rttov trasmittance from surface (clear column)
    &  zrad_tb_fw      (1:inrt,1:inchan), &  ! out: TB's
    &  zrad_tb_clr     (1:inrt,1:inchan), &  ! out: TB's assuming clear sky (forward only)
    &  ztau          (1:inrt,1:inchan,:))  ! out: space-to-level transmittances

  !* Restore to kproma-array                     
  do iprof = 1, inproc
    i = jprof (iprof)
    irt = jrt   (iprof) 

    yd_mwave_rad (i) % fw         (1:inchan) = zrad_tb_fw      (irt,1:inchan)
    yd_mwave_rad (i) % clr        (1:inchan) = zrad_tb_clr     (irt,1:inchan)
    yd_mwave_rad (i) % emis_rtin  (1:inchan) = zrad_ee_fw      (irt,1:inchan)
    yd_mwave_rad (i) % emis_rtout (1:inchan) = zrad_ee_out     (irt,1:inchan)
    yd_mwave_rad (i) % tausfc_clr (1:inchan) = zrad_tausfc_clr (irt,1:inchan) 

    ! Compute "jacobian" (really weighting function) peak and half-width for EnKF localisation    
    call jacobian_peak( mwave_id(jsat) % sensid, inchan, ichanid(1:inchan), klev+1, &
      & ztau(irt,1:inchan,:), zphys_ph_fw(irt,:), zpeakp(1:inchan,:), &
      & ipeakl(1:inchan,:))        

    yd_mwave_rad (i) % jacobian_peak  (1:inchan) = zpeakp (1:inchan,1)
    yd_mwave_rad (i) % jacobian_hpeak (1:inchan) = zpeakp (1:inchan,2)

  enddo

endif
   
! Perform VarBC bias correction
if (lvarbc .and. lifstraj) then

  zxpred(:,:) = rmdi
  zomf(:,:) = rmdi
  ixvarbc(:,:)=0.0_JPRB

  ! Fill arrays for varbc
  do i = 1, kobs

    icount(i)            = inchan
    ixvarbc(i,1:inchan)  = yd_mwave_rad (i) % varbc_ix (1:inchan)
    znv(i)               = yd_mwave_rad (i) % nvang
    zsolzenang(i)        = RMDI ! not needed for all-sky yet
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

    do ich = 1, inchan
      if (.not. mwave_serious(yd_mwave_rad (i) % screen (ich)) ) then
        ! departure before bias correction for VarBC histogram
        zomf(i,ich) = yd_mwave_rad (i) % obs (ich) - yd_mwave_rad (i) % fw (ich)
      endif
    enddo

  enddo

  ! VarBC predictor computations  
  call varbc_pred_rad (kobs, kobs, &
   & zphys_p_fw, zphys_z_fw, zphys_q_fw, zphys_lsm, &
   & zphys_sim, zphys_tsfc_fw, zphys_u10_fw, zphys_v10_fw, &
   & znv, zsolzenang, zsolhour, &
   & klev, jpmxnpred, zxpred, ldstats=.true.)

  call varbc_accum_stats ( zxpred, ixvarbc(:,1:maxval(icount)), jpmxnpred, kobs, maxval(icount) )
  
  ! VarBC bias computation 
  call varbc_bias (ixvarbc(:,1:maxval(icount)), maxval(icount), icount, kobs, kobs, &
   & jpmxnpred, zxpred, zrad_bias(:,1:maxval(icount)))

  ! Acumulate FG departure histograms
  call varbc_hist (ixvarbc(:,1:maxval(icount)), maxval(icount), icount, kobs, kobs, &
   & zomf(:,1:maxval(icount)))

else
  zrad_bias(:,:) = RMDI
endif

! Store bias
do i = 1, kobs     
  yd_mwave_rad (i) % bias (1:inchan) = zrad_bias (i,1:inchan)
enddo

! Setup observation errors, perform further QC, and get diagnostics
if (lifstraj) call mwave_obsop_traj(kobs, klev, kmaxchannels, yd_mwave_rad)

if (lhook) call dr_hook ('MWAVE_OBSOP',1,zhook_handle) 

end subroutine mwave_obsop
