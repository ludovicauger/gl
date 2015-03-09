subroutine mwave_obsop_tl (kobs, klev, kmaxchannels, &     ! in: dimensions  
                      &  yd_mwave_phys_fw, yd_mwave_phys_tl, yd_mwave_rad, &  ! in/out: 2d/3d fields, FW/TL
                      &  ldmwave_adtest)

!**** Tangent-linear of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call TL of RTTOV-interface of observation operator

!     MWAVE_OBSOP_TL is called from CALLPARTL (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!     21-Nov-2007     A. Geer   RTTOV9 compatible
!     23 April 2008   A. Geer   Extension to multiple sensors
!     07 May   2008   A. Geer   Calculate diags and correct obs error
!     23 Sep   2008   A. Geer   Zenith and elevation; tidying to make it diffable.
!     09 Mar  2009    W. Bell   Add azimuth angles for windsat-like sensors
!     10 June  2009   A. Geer   Per-channel status flag; passive mode enabled
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     07-Apr-2010     A. Geer   Cloud / precip fraction consistent with physics 
!     21-Sep-2010     A. Geer   All-sky AMSU-A
!     20-Apr-2011     A. Geer   Rescale snow only for AMSU-A 
!     14-Dec-2011     A. Geer   Runs in obs space (HOP) rather than model (CALLPAR)
!     13-Dec-2012     A. Geer   Use mass mixing ratio; remove snow rescaling
!     10-Feb-2014     A. Geer   Optional M. Kazumori azimuth scheme

!**** MODULES      

!* KIND     
use parkind1,   only: jpim, jprb
use yomhook ,   only: lhook, dr_hook

!* IFS
use yommwave,   only: mwave_phys_type, mwave_rad_type, mwave_id, & 
                    & rlimit_obs_err, mwave_land, mwave_ocean, mwave_coast, mwave_negative_q, &
                    & mwave_ok, mwave_ok_a1, ldmwave_test, &
                    & mwave_last_timestep, ldrevised_azimuth
use parmwave,   only: rmissing_angle, imwave_cfrac, rmostly_ocean, rmostly_land
use yomcst  ,   only: rg
use yomancs,    only: rmdi
use yomvar,     only: lvarbc, lrepro4dvar
use varbc_eval, only: varbc_biastl
use varbc_pred, only: jpmxnpred, varbc_pred_rad
use yomcoctp,   only: nssmi

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kobs, klev, kmaxchannels

type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kobs), yd_mwave_phys_tl (kobs)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (kobs)

logical, intent(in), optional :: ldmwave_adtest

!* OTHER
integer (kind=jpim) :: iprof, inproc, inrt, i, inchan, ich, jsat, jduplicate, irt
integer (kind=jpim) :: iduplicate
integer (kind=jpim), dimension (kobs) :: jprof, jrt

real    (kind=jprb), dimension (kobs,klev+1) :: zphys_ph_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_rain_fw, zphys_snow_fw, zphys_crain_fw, zphys_csnow_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_cwc_fw, zphys_cic_fw , zphys_cc_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_p_fw, zphys_t_fw, zphys_z_fw, zphys_q_fw
real    (kind=jprb), dimension (kobs)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kobs)        :: zphys_lsm, zphys_sim, zphys_tsfc_fw, zphys_lat, zphys_elevation
real    (kind=jprb), dimension (kobs)        :: zrad_zen,zrad_azi

real    (kind=jprb), dimension (kobs,klev+1) :: zphys_ph_tl  
real    (kind=jprb), dimension (kobs,klev)   :: zphys_rain_tl, zphys_snow_tl, zphys_crain_tl, zphys_csnow_tl  
real    (kind=jprb), dimension (kobs,klev)   :: zphys_cwc_tl, zphys_cic_tl , zphys_cc_tl
real    (kind=jprb), dimension (kobs,klev)   :: zphys_p_tl  , zphys_t_tl   , zphys_q_tl  
real    (kind=jprb), dimension (kobs)        :: zphys_u10_tl, zphys_v10_tl , zphys_t2m_tl , zphys_q2m_tl
real    (kind=jprb), dimension (kobs)        :: zphys_tsfc_tl
             
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_fw
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_tl
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_ee_fw
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_bias_tl
             
real    (kind=jprb), dimension (kobs)              :: zcfrac_fw, zcfrac_tl, zcfrac_phys_tl

! Varbc stuff
integer (kind=jpim), dimension (kobs)              :: icount
real    (kind=jprb), dimension (kobs)              :: znv, zsolzenang, zsolhour
real    (kind=jprb), dimension (kobs)              :: zlat,zlon
integer (kind=jpim), dimension (kobs,kmaxchannels) :: ixvarbc
real    (kind=jprb), dimension (0:jpmxnpred,kobs)  :: zxpred
integer (kind=jpim)                                :: iscanpos(1)
real    (kind=jprb)                                :: zzeang(1), znvang(1)

logical :: lluse_channel(kobs,kmaxchannels)
logical :: lltestad
logical :: llrtsim

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
!#include "mwave_obsop_rttov_tl.intfb.h"
#include "mwave_cpfrac.intfb.h"
#include "mwave_flux_to_mmr.intfb.h"
#include "hsatang.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',0,zhook_handle)

if (present(ldmwave_adtest)) then 
  lltestad = ldmwave_adtest 
else 
  lltestad = .false.
endif

! Assume only one sensor per call
jsat = yd_mwave_rad (1) % isat 
inchan = mwave_id (jsat) % nchannels 

! Preparations
do i = 1, kobs

  ! AJGDB (this and ad): is there a nicer way of doing land and q check which is "inelegant" as below?

  !* Check that the GP model TL/AD is actually available (it's not in last timestep)
  if ( abs(yd_mwave_phys_tl (i) % cc (klev) - RMDI) < 1E-2_JPRB ) then
    yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_last_timestep)
  endif

  !* Re-check land-sea contamination (resolution dependent) and for negative q after screening
  if (mwave_id(jsat) % obs_over_land) then
  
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
   
  !* Calculate cloud / precip fraction
  call mwave_cpfrac ( &
   & klev, &                 ! in  : dimensions   
   & jsat,            &      ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (i), & ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag (imwave_cfrac), &   ! out: cloud/precip fraction
   & yd_mwave_phys_tl (i), & ! in: 2d/3d fields, TL
   & zcfrac_phys_tl(i))      ! out: TL cloud/precip fraction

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
lluse_channel(:,:) = .false.

do i = 1, kobs

  if ( mwave_ok_a1(yd_mwave_rad (i) % screen(1:inchan)) ) then 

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

      zphys_p_tl    (inrt,1:klev)   = yd_mwave_phys_tl (i) % p   (1:klev)
      zphys_ph_tl   (inrt,1:klev+1) = yd_mwave_phys_tl (i) % ph  (1:klev+1)
      zphys_t_tl    (inrt,1:klev)   = yd_mwave_phys_tl (i) % t   (1:klev) 
      zphys_q_tl    (inrt,1:klev)   = yd_mwave_phys_tl (i) % q   (1:klev) 
 
      zphys_cwc_tl  (inrt,1:klev)   = yd_mwave_phys_tl (i) % cwc (1:klev) 
      zphys_cic_tl  (inrt,1:klev)   = yd_mwave_phys_tl (i) % cic (1:klev) 
      zphys_cc_tl   (inrt,1:klev)   = yd_mwave_phys_tl (i) % cc  (1:klev)

      zphys_t2m_tl  (inrt) = yd_mwave_phys_tl (i) % t2m
      zphys_q2m_tl  (inrt) = yd_mwave_phys_tl (i) % q2m
      zphys_u10_tl  (inrt) = yd_mwave_phys_tl (i) % u10
      zphys_v10_tl  (inrt) = yd_mwave_phys_tl (i) % v10
      zphys_tsfc_tl (inrt) = yd_mwave_phys_tl (i) % tsk 

      zcfrac_tl (inrt) = zcfrac_phys_tl(i)

      ! Convert to kg/kg 
      call mwave_flux_to_mmr(klev, jsat, ldrain=.true., &
        & pflux_fw = yd_mwave_phys_fw(i) % rfl, pcont_fw = zphys_rain_fw (inrt,1:klev), &
        & ppres_fw = yd_mwave_phys_fw(i) % p,   ptemp_fw = yd_mwave_phys_fw(i) % t,     &
        & pflux_tl = yd_mwave_phys_tl(i) % rfl, pcont_tl = zphys_rain_tl (inrt,1:klev), &
        & ppres_tl = yd_mwave_phys_tl(i) % p,   ptemp_tl = yd_mwave_phys_tl(i) % t      )

      call mwave_flux_to_mmr(klev, jsat, ldrain=.false., &
        & pflux_fw = yd_mwave_phys_fw(i) % sfl, pcont_fw = zphys_snow_fw (inrt,1:klev), &
        & ppres_fw = yd_mwave_phys_fw(i) % p,   ptemp_fw = yd_mwave_phys_fw(i) % t,     &
        & pflux_tl = yd_mwave_phys_tl(i) % sfl, pcont_tl = zphys_snow_tl (inrt,1:klev), &
        & ppres_tl = yd_mwave_phys_tl(i) % p,   ptemp_tl = yd_mwave_phys_tl(i) % t      )

      call mwave_flux_to_mmr(klev, jsat, ldrain=.true., &
        & pflux_fw = yd_mwave_phys_fw(i) % crfl, pcont_fw = zphys_crain_fw (inrt,1:klev), &
        & ppres_fw = yd_mwave_phys_fw(i) % p,    ptemp_fw = yd_mwave_phys_fw(i) % t,      &
        & pflux_tl = yd_mwave_phys_tl(i) % crfl, pcont_tl = zphys_crain_tl (inrt,1:klev), &
        & ppres_tl = yd_mwave_phys_tl(i) % p,    ptemp_tl = yd_mwave_phys_tl(i) % t      )

      call mwave_flux_to_mmr(klev, jsat, ldrain=.false., &
        & pflux_fw = yd_mwave_phys_fw(i) % csfl, pcont_fw = zphys_csnow_fw (inrt,1:klev), &
        & ppres_fw = yd_mwave_phys_fw(i) % p,    ptemp_fw = yd_mwave_phys_fw(i) % t,      &
        & pflux_tl = yd_mwave_phys_tl(i) % csfl, pcont_tl = zphys_csnow_tl (inrt,1:klev), &
        & ppres_tl = yd_mwave_phys_tl(i) % p,    ptemp_tl = yd_mwave_phys_tl(i) % t      )

    else

      ! This observation will not be explicitly simulated but will
      ! use R/T output from another observation at same grid point
      jrt(inproc) = jrt(jduplicate)

    endif

    ! Adjoint & TL only : save time by not computing channels with v. high errors.
    ! Where several observations are grouped into one R/T calculation, the smallest 
    ! error will apply.
    do ich = 1, inchan
      if (yd_mwave_rad (i) % oerr(ich) < rlimit_obs_err &
       &  .and. mwave_ok( yd_mwave_rad (i) % screen (ich)) ) then
          lluse_channel(jrt(inproc),ich) = lluse_channel(jrt(inproc),ich) .or. .true.
      endif
    enddo

  endif
enddo                          

if (inrt > 0) then
                              
  !* RTTOV-SCATT
  call mwave_obsop_rttov_tl (klev, inrt, & ! in: levels, profiles
    &  inchan                           , &  ! in: channels
    &  lluse_channel  (1:inrt,1:inchan), & ! in: which channels to do computations for
    &  ldrevised_azimuth              , &  ! in: new RWD ocean emis scheme
    &  jsat                             , &  ! in: satellite/sensor index
    &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
    &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
    &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
    &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
    &  zphys_rain_fw  (1:inrt,:)      , &  ! in: rain mmr (large scale)
    &  zphys_snow_fw  (1:inrt,:)      , &  ! in: snow mmr (large scale)
    &  zphys_crain_fw (1:inrt,:)      , &  ! in: rain mmr (convective)
    &  zphys_csnow_fw (1:inrt,:)      , &  ! in: snow mmr (convective)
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
    &  zphys_p_tl    (1:inrt,:)       , &  ! in: pressure, TL
    &  zphys_ph_tl   (1:inrt,:)       , &  ! in: pressure half levels, TL
    &  zphys_t_tl    (1:inrt,:)       , &  ! in: temperature, TL
    &  zphys_q_tl    (1:inrt,:)       , &  ! in: spec. humidity, TL
    &  zphys_rain_tl  (1:inrt,:)      , &  ! in: rain mmr (large scale)
    &  zphys_snow_tl  (1:inrt,:)      , &  ! in: snow mmr (large scale)
    &  zphys_crain_tl (1:inrt,:)      , &  ! in: rain mmr (convective)
    &  zphys_csnow_tl (1:inrt,:)      , &  ! in: snow mmr (convective)
    &  zphys_cwc_tl  (1:inrt,:)       , &  ! in: cloud water content, TL 
    &  zphys_cic_tl  (1:inrt,:)       , &  ! in: cloud ice content, TL 
    &  zphys_cc_tl   (1:inrt,:)       , &  ! in: cloud coverage, TL    
    &  zphys_t2m_tl  (1:inrt)         , &  ! in: 2m-temperature, TL
    &  zphys_q2m_tl  (1:inrt)         , &  ! in: 2m-spec. humdity, TL                            
    &  zphys_u10_tl  (1:inrt)         , &  ! in: 10m-u windspeed, TL
    &  zphys_v10_tl  (1:inrt)         , &  ! in: 10m-v windspeed, TL
    &  zphys_tsfc_tl (1:inrt)         , &  ! in: skin temperature, TL      
    &  zcfrac_tl     (1:inrt)         , &  ! in: cloud frac TL  
    &  zrad_ee_fw    (1:inrt,1:inchan), &  ! inout: emissivity
    &  zrad_tb_fw    (1:inrt,1:inchan), &  ! out: TB's
    &  zrad_tb_tl    (1:inrt,1:inchan))    ! out: TB's, TL

  !* Restore to kproma-array                     
  do iprof = 1, inproc
    i = jprof (iprof)
    irt = jrt (iprof)

    yd_mwave_rad (i) % fw    (1:inchan) = zrad_tb_fw (irt,1:inchan)
    yd_mwave_rad (i) % emis_rtin (1:inchan) = zrad_ee_fw (irt,1:inchan)
    do ich = 1, inchan
      if (mwave_ok( yd_mwave_rad (i) % screen (ich))) then
        yd_mwave_rad (i) % tl (ich) = zrad_tb_tl (irt,ich)
      else
        yd_mwave_rad (i) % tl (ich) = 0.0_JPRB
      endif
    enddo
  enddo
endif

if (ldmwave_test .and. inrt > 0) then

  !* Adjoint test
  call mwave_obsop_rttov_adtest (klev, inrt, &
    &  inchan                           , &  ! in: channels, max. channels
    &  lluse_channel  (1:inrt,1:inchan), & ! in: which channels to do computations for
    &  ldrevised_azimuth              , &  ! in: new RWD ocean emis scheme
    &  jsat                             , &  ! in: satellite/sensor index
    &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
    &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
    &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
    &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
    &  zphys_rain_fw (1:inrt,:)       , &  ! in: rain mmr (large scale)
    &  zphys_snow_fw (1:inrt,:)       , &  ! in: snow mmr (large scale)
    &  zphys_crain_fw(1:inrt,:)       , &  ! in: rain mmr (convective)
    &  zphys_csnow_fw(1:inrt,:)       , &  ! in: snow mmr (convective)
    &  zphys_cwc_fw  (1:inrt,:)       , &  ! in: cloud water content 
    &  zphys_cic_fw  (1:inrt,:)       , &  ! in: cloud ice content 
    &  zphys_cc_fw   (1:inrt,:)       , &  ! in: cloud coverage    
    &  zphys_t2m_fw  (1:inrt)         , &  ! in: 2m-temperature
    &  zphys_q2m_fw  (1:inrt)         , &  ! in: 2m-spec. humdity                            
    &  zphys_u10_fw  (1:inrt)         , &  ! in: 10m-u windspeed
    &  zphys_v10_fw  (1:inrt)         , &  ! in: 10m-v windspeed
    &  zphys_tsfc_fw (1:inrt)         , &  ! in: skin temperature 
    &  zcfrac_fw     (1:inrt)         , &  ! in: cloud frac FW 
    &  zphys_sim     (1:inrt)         , &  ! in: sea-ice mask 
    &  zphys_lat     (1:inrt)         , &  ! in: latitude (degrees)    
    &  zphys_elevation (1:inrt)       , &  ! in: surface elevation (m)   
    &  zrad_zen      (1:inrt)         , &  ! in: satellite zenith angle        
    &  zrad_azi      (1:inrt)         , &  ! in: satellite azimuth angle      
    &  zphys_p_tl    (1:inrt,:)       , &  ! in: pressure, TL
    &  zphys_ph_tl   (1:inrt,:)       , &  ! in: pressure half levels, TL
    &  zphys_t_tl    (1:inrt,:)       , &  ! in: temperature, TL
    &  zphys_q_tl    (1:inrt,:)       , &  ! in: spec. humidity, TL
    &  zphys_rain_tl (1:inrt,:)       , &  ! in: rain mmr (large scale)
    &  zphys_snow_tl (1:inrt,:)       , &  ! in: snow mmr (large scale)
    &  zphys_crain_tl(1:inrt,:)       , &  ! in: rain mmr (convective)
    &  zphys_csnow_tl(1:inrt,:)       , &  ! in: snow mmr (convective)
    &  zphys_cwc_tl  (1:inrt,:)       , &  ! in: cloud water content, TL 
    &  zphys_cic_tl  (1:inrt,:)       , &  ! in: cloud ice content, TL 
    &  zphys_cc_tl   (1:inrt,:)       , &  ! in: cloud coverage, TL    
    &  zphys_t2m_tl  (1:inrt)         , &  ! in: 2m-temperature, TL
    &  zphys_q2m_tl  (1:inrt)         , &  ! in: 2m-spec. humdity, TL                            
    &  zphys_u10_tl  (1:inrt)         , &  ! in: 10m-u windspeed, TL
    &  zphys_v10_tl  (1:inrt)         , &  ! in: 10m-v windspeed, TL
    &  zphys_tsfc_tl (1:inrt)         , &
    &  zcfrac_tl     (1:inrt)         , &  ! in: cloud frac TL 
    &  zrad_ee_fw    (1:inrt,1:inchan) )            !     
endif

! Perform VarBC bias correction
if (lvarbc .and. .not. lltestad) then

  ! Fill arrays for varbc
  do i = 1, kobs    

    icount(i)            = inchan
    ixvarbc(i,1:inchan)  = yd_mwave_rad (i) % varbc_ix (1:inchan)
    znv(i)               = yd_mwave_rad (i) % nvang
    zsolzenang(i)        = RMDI ! not needed for all-sky yet
    zsolhour(i)          = mod( yd_mwave_rad (i) % obtime / 10000 &
                       & + mod( yd_mwave_rad (i) % obtime / 100, 100) / 60.0_jprb &
                       & + yd_mwave_rad (i) % lon / 15.0_jprb + 24.0_jprb, 24.0_jprb) 
    zlat(i)              = yd_mwave_rad (i) % lat
    zlon(i)              = yd_mwave_rad (i) % lon
    if (zlon(i) < 0.0_JPRB) zlon(i) = zlon(i) + 360.0_JPRB 
    zrad_bias_tl(i,:)    = 0.0_JPRB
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
  zxpred(:,:)=RMDI
  call varbc_pred_rad (kobs, kobs, &
   & zphys_p_fw, zphys_z_fw, zphys_q_fw, zphys_lsm, &
   & zphys_sim, zphys_tsfc_fw, zphys_u10_fw, zphys_v10_fw, &
   & znv, zsolzenang, zsolhour, &
   & klev, jpmxnpred, zxpred, ldstats=.false.)

  ! VarBC bias computation 
  call varbc_biastl (ixvarbc(:,1:maxval(icount)), maxval(icount), icount, kobs, kobs, &
   & jpmxnpred, zxpred, zlat, zlon, zrad_bias_tl(:,1:maxval(icount)))

else
  zrad_bias_tl(:,:) = 0.0_JPRB
endif

! Store bias
do i = 1, kobs
  do ich = 1,inchan
    if ( mwave_ok(yd_mwave_rad (i) % screen(ich)) ) then 
      yd_mwave_rad (i) % tl (ich) = yd_mwave_rad (i) % tl (ich) &
                                 & + zrad_bias_tl (i,ich)
    endif
  enddo
enddo

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',1,zhook_handle) 

end subroutine mwave_obsop_tl
