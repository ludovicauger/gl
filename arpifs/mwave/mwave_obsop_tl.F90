subroutine mwave_obsop_tl (kobs, klev, kmaxchannels, &     ! in: dimensions  
                      &  kuse, &                           ! in: obs to be processed         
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

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, mwave_id, n_satsens, & 
                  & rscale_snow, rlimit_obs_err, &
                  & mwave_ok, mwave_ok_a1, ldmwave_test, mwave_done_tl
use parmwave, only: rmissing_angle, imwave_cfrac
use yomcst  , only: rpi
use yomtvrad, only: msensor_windsat
use yomancs,  only: rmdi
use yomvar,   only: lvarbc
use varbc_eval, only: varbc_biastl
use varbc_pred, only: jpmxnpred, varbc_pred_rad
use yomcoctp, only : nssmi

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kobs, klev, kmaxchannels
integer (kind=jpim), intent    (in)    :: kuse(kobs)

type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kobs), yd_mwave_phys_tl (kobs)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (:)

logical, intent(in), optional :: ldmwave_adtest

!* OTHER
integer (kind=jpim) :: iprof, inproc, inrt, i, inchan, ich, j, jsat, jduplicate, irt
integer (kind=jpim) :: iduplicate
integer (kind=jpim), dimension (kobs) :: jprof, jrt

real    (kind=jprb), dimension (kobs,klev+1) :: zphys_ph_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_rfl_fw, zphys_sfl_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_cwc_fw, zphys_cic_fw , zphys_cc_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_p_fw, zphys_t_fw, zphys_z_fw, zphys_q_fw
real    (kind=jprb), dimension (kobs)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kobs)        :: zphys_lsm, zphys_sim, zphys_tsfc_fw, zphys_lat, zphys_elevation
real    (kind=jprb), dimension (kobs)        :: zrad_zen,zrad_azi

real    (kind=jprb), dimension (kobs,klev+1) :: zphys_ph_tl  
real    (kind=jprb), dimension (kobs,klev)   :: zphys_rfl_tl, zphys_sfl_tl  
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
#include "hsatang.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',0,zhook_handle)

if (present(ldmwave_adtest)) then 
  lltestad = ldmwave_adtest 
else 
  lltestad = .false.
endif

! Preparations
do j = 1, kobs

  i = kuse(j)      
  jsat = yd_mwave_rad (i) % isat 
  inchan = mwave_id (jsat) % nchannels 

  !* Calculate cloud / precip fraction
  call mwave_cpfrac ( &
   & klev, &                 ! in  : dimensions   
   & jsat,            &      ! in : satellite ID (for mwave) 
   & yd_mwave_phys_fw (j), & ! in: 2d/3d fields, FW
   & yd_mwave_rad (i) % diag (imwave_cfrac), &   ! out: cloud/precip fraction
   & yd_mwave_phys_tl (j), & ! in: 2d/3d fields, TL
   & zcfrac_phys_tl(j))      ! out: TL cloud/precip fraction

  !* Get zenith (if not already known) and nadir viewing angles
  iscanpos = yd_mwave_rad (i) % scanpos
  call hsatang( 1, 1, 0, mwave_id(jsat) % satseries, nssmi, &
    & mwave_id(jsat) % satgrp, znvang, zzeang, iscanpos)
  if ( yd_mwave_rad (i) % zenith == rmissing_angle ) then 
    yd_mwave_rad (i) % zenith = zzeang(1) ! Not in ODB for SSM/I, SSMIS, AMSR-E
  endif
  yd_mwave_rad (i) % nvang = znvang(1)

enddo

! call RTTOV one satellite/sensor at a time
do jsat = 1, n_satsens

  inproc = 0
  inrt   = 0
  inchan = mwave_id (jsat) % nchannels
  lluse_channel(:,:) = .false.

  do j = 1, kobs
    i = kuse(j)

    if( yd_mwave_rad (i) % isat /= jsat ) cycle 

    ! indicate that TL operator has been reached, for later check in HOPTL
    do ich = 1, inchan
      yd_mwave_rad (i) % screen(ich) = ibset(yd_mwave_rad (i) % screen(ich),mwave_done_tl)
    enddo

    if ( mwave_ok_a1(yd_mwave_rad (i) % screen(1:inchan)) ) then 

      inproc = inproc + 1
      jprof (inproc) = i

      ! avoid simulating the same grid point more than once, if we don't need to
      llrtsim = .true.
      do jduplicate = 1, inproc-1  
        iduplicate = jprof(jduplicate)   

        if (yd_mwave_rad (iduplicate) % jrof == yd_mwave_rad (i) % jrof) then
          if( mwave_id(jsat) % lgridpoint  .or. &
           &  abs(zrad_zen(jrt(jduplicate)) - yd_mwave_rad (i) % zenith) < 0.2_JPRB ) then

            llrtsim = .false. 
            exit

          endif
        endif
      enddo  
      if(llrtsim) then

        inrt = inrt + 1
        jrt(inproc) = inrt

        zphys_p_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % p   (1:klev)
        zphys_ph_fw   (inrt,1:klev+1) = yd_mwave_phys_fw (j) % ph  (1:klev+1)
        zphys_t_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % t   (1:klev) 
        zphys_z_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % z   (1:klev) 
        zphys_q_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % q   (1:klev) 

        zphys_rfl_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % rfl (1:klev)  &
                                    & + yd_mwave_phys_fw (j) % crfl(1:klev)
        zphys_sfl_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % sfl (1:klev) * rscale_snow &
                                    & + yd_mwave_phys_fw (j) % csfl(1:klev) * rscale_snow  
        zphys_cwc_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % cwc (1:klev) 
        zphys_cic_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % cic (1:klev) 
        zphys_cc_fw   (inrt,1:klev)   = yd_mwave_phys_fw (j) % cc  (1:klev)

        zphys_t2m_fw  (inrt) = yd_mwave_phys_fw (j) % t2m
        zphys_q2m_fw  (inrt) = yd_mwave_phys_fw (j) % q2m
        zphys_u10_fw  (inrt) = yd_mwave_phys_fw (j) % u10
        zphys_v10_fw  (inrt) = yd_mwave_phys_fw (j) % v10
        zphys_tsfc_fw (inrt) = yd_mwave_phys_fw (j) % tsk 

        zphys_lsm     (inrt) = yd_mwave_phys_fw (j) % lsm
        zphys_sim     (inrt) = yd_mwave_phys_fw (j) % sim
        zphys_lat     (inrt) = asin( yd_mwave_phys_fw (j) % slat ) * 180.0_JPRB / rpi
        zphys_elevation (inrt) = yd_mwave_phys_fw (j) % orog ! metres

        zcfrac_fw (inrt) = yd_mwave_rad (i) % diag (imwave_cfrac)
        zrad_zen  (inrt) = yd_mwave_rad (i) % zenith

        if ( yd_mwave_rad (i) % azimuth /= rmissing_angle .and. &
        &  mwave_id(jsat) % sensid == msensor_windsat ) then 
        ! Windsat requires azimuth angle for emissivity calculation
          zrad_azi (inrt) = yd_mwave_rad (i) % azimuth
        else
        ! Set azimuth angle to RMDI to trigger FASTEM-2 behaviour, i.e.
        ! no azimuth dependence.
          zrad_azi (inrt) = rmdi 
        endif

        zrad_ee_fw (inrt,1:inchan) = yd_mwave_rad (i) % pers1 (1:inchan)

        zphys_p_tl    (inrt,1:klev)   = yd_mwave_phys_tl (j) % p   (1:klev)
        zphys_ph_tl   (inrt,1:klev+1) = yd_mwave_phys_tl (j) % ph  (1:klev+1)
        zphys_t_tl    (inrt,1:klev)   = yd_mwave_phys_tl (j) % t   (1:klev) 
        zphys_q_tl    (inrt,1:klev)   = yd_mwave_phys_tl (j) % q   (1:klev) 
        zphys_rfl_tl  (inrt,1:klev)   = yd_mwave_phys_tl (j) % rfl (1:klev) &
                                    & + yd_mwave_phys_tl (j) % crfl(1:klev)
        zphys_sfl_tl  (inrt,1:klev)   = yd_mwave_phys_tl (j) % sfl (1:klev) * rscale_snow &
                                    & + yd_mwave_phys_tl (j) % csfl(1:klev) * rscale_snow 
        zphys_cwc_tl  (inrt,1:klev)   = yd_mwave_phys_tl (j) % cwc (1:klev) 
        zphys_cic_tl  (inrt,1:klev)   = yd_mwave_phys_tl (j) % cic (1:klev) 
        zphys_cc_tl   (inrt,1:klev)   = yd_mwave_phys_tl (j) % cc  (1:klev)
        zphys_t2m_tl  (inrt) = yd_mwave_phys_tl (j) % t2m
        zphys_q2m_tl  (inrt) = yd_mwave_phys_tl (j) % q2m
        zphys_u10_tl  (inrt) = yd_mwave_phys_tl (j) % u10
        zphys_v10_tl  (inrt) = yd_mwave_phys_tl (j) % v10
        zphys_tsfc_tl (inrt) = yd_mwave_phys_tl (j) % tsk 
 
        zcfrac_tl (inrt) = zcfrac_phys_tl(j)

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
      &  jsat                             , &  ! in: satellite/sensor index
      &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
      &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
      &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
      &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
      &  zphys_rfl_fw  (1:inrt,:)       , &  ! in: rain flux 
      &  zphys_sfl_fw  (1:inrt,:)       , &  ! in: snow flux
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
      &  zphys_rfl_tl  (1:inrt,:)       , &  ! in: rain flux, TL 
      &  zphys_sfl_tl  (1:inrt,:)       , &  ! in: snow flux, TL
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
      yd_mwave_rad (i) % tl    (1:inchan) = zrad_tb_tl (irt,1:inchan)
      yd_mwave_rad (i) % pers1 (1:inchan) = zrad_ee_fw (irt,1:inchan)

    enddo
  endif

  if (ldmwave_test .and. inrt > 0) then

    !* Adjoint test
    call mwave_obsop_rttov_adtest (klev, inrt, &
      &  inchan                           , &  ! in: channels, max. channels
      &  lluse_channel  (1:inrt,1:inchan), & ! in: which channels to do computations for
      &  jsat                             , &  ! in: satellite/sensor index
      &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
      &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
      &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
      &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
      &  zphys_rfl_fw  (1:inrt,:)       , &  ! in: rain flux 
      &  zphys_sfl_fw  (1:inrt,:)       , &  ! in: snow flux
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
      &  zphys_rfl_tl  (1:inrt,:)       , &  ! in: rain flux, TL 
      &  zphys_sfl_tl  (1:inrt,:)       , &  ! in: snow flux, TL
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

enddo

! Perform VarBC bias correction
if (lvarbc .and. .not. lltestad) then

  ! Fill arrays for varbc
  do j = 1, kobs
    i = kuse(j)      
    jsat = yd_mwave_rad (i) % isat 
    inchan = mwave_id (jsat) % nchannels 

    icount(j)            = inchan
    ixvarbc(j,1:inchan)  = yd_mwave_rad (i) % varbc_ix (1:inchan)
    znv(j)               = yd_mwave_rad (i) % nvang
    zsolzenang(j)        = RMDI ! not needed for all-sky yet
    zsolhour(j)          = mod( yd_mwave_rad (i) % obtime / 10000 &
                       & + mod( yd_mwave_rad (i) % obtime / 100, 100) / 60.0_jprb &
                       & + yd_mwave_rad (i) % lon / 15.0_jprb + 24.0_jprb, 24.0_jprb) 
    zlat(j)              = yd_mwave_rad (i) % lat
    zlon(j)              = yd_mwave_rad (i) % lon
    if (zlon(j) < 0.0_JPRB) zlon(j) = zlon(j) + 360.0_JPRB  
    zrad_bias_tl(j,:)    = 0.0_JPRB
    zphys_p_fw(j,1:klev) = yd_mwave_phys_fw (j) % p (1:klev) ! ugly to copy but F90 leaves no choice?
    zphys_z_fw(j,1:klev) = yd_mwave_phys_fw (j) % z (1:klev)
    zphys_q_fw(j,1:klev) = yd_mwave_phys_fw (j) % q (1:klev)

  enddo

  ! VarBC predictor computations  
  call varbc_pred_rad (kobs, kobs, maxval(icount), icount, ixvarbc(:,1:maxval(icount)), &
   & zphys_p_fw, zphys_z_fw, zphys_q_fw, yd_mwave_phys_fw (:) % lsm, &
   & yd_mwave_phys_fw (:) % sim, yd_mwave_phys_fw (:) % tsk, &
   & yd_mwave_phys_fw (:) % u10, yd_mwave_phys_fw (:) % v10, &
   & znv, zsolzenang, zsolhour, &
   & klev, jpmxnpred, zxpred, ldstats=.false.)

  ! VarBC bias computation 
  call varbc_biastl (ixvarbc(:,1:maxval(icount)), maxval(icount), icount, kobs, kobs, &
   & jpmxnpred, zxpred, zlat, zlon, zrad_bias_tl(:,1:maxval(icount)))

else
  zrad_bias_tl(:,:) = 0.0_JPRB
endif

! Store bias
do j = 1, kobs
  i = kuse(j)      
  jsat = yd_mwave_rad (i) % isat 
  inchan = mwave_id (jsat) % nchannels 

  do ich = 1,inchan
    if ( mwave_ok(yd_mwave_rad (i) % screen(ich)) ) then 
      yd_mwave_rad (i) % tl (ich) = yd_mwave_rad (i) % tl (ich) &
                                 & + zrad_bias_tl (j,ich)
  endif
  enddo

enddo

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',1,zhook_handle) 

end subroutine mwave_obsop_tl
