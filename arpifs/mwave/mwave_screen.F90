subroutine mwave_screen (kobs, klev, kmaxchannels, &   ! in    : dimensions        
 & yd_mwave_phys, yd_mwave_rad)                  ! in/out: 2d/3d fields


!**** Observation screening for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Pre-screening        

!     MWAVE_SCREEN is called from CALLPAR (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR
!                               Use new F90 types
!     February 2008 , P. Bauer, Added AD-based sensitivity check
!     16-Apr-2008     A. Geer   Extension to multiple sensors
!     01-Oct-2008     A. Geer   Tidied and now works properly with multiple sensors 
!     10-Jun-2009     A. Geer   Status flag is now per-channel; passive monitoring
!                               is possible; reject obs if important channels are missing.
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     21-Sep-2010     A. Geer   All-sky AMSU-A
!     01-Feb-2013     F. Baordo Passive ssmis obs over land + emissivity estimation implemented within rttov_scatt
!     04-Oct-2013     A. Geer   MHS; obs over sea-ice

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_id, rlimit_lat, mwave_phys_type, mwave_rad_type, &
 & ldmwave_sens, mwave_missing, &
 & mwave_obs_tb,  mwave_negative_q, mwave_tsfc, mwave_land, mwave_ocean, mwave_coast,         &
 & mwave_ifs_sea_ice, mwave_obs_sea_ice, mwave_latitude, mwave_active, mwave_orog, mwave_tau, &
 & mwave_ok, mwave_ok_a1, mwave_sea_ice_assim, &
 & mwave_missing_tb, ldmwave_land, &
 & mwave_chan_imager, mwave_chan_trop, luse_tau_screening   
use parmwave, only: rmwave_no_emis, rmostly_land
use yomsats,  only: msensor_amsua, msensor_mhs
use yomancs,  only: rmdi, radians, rdegrees
use yomcst,   only: rg

implicit none

!* Common variables
integer (kind=jpim), intent (in)       :: kobs, klev, kmaxchannels

type (mwave_phys_type), intent (inout) :: yd_mwave_phys (kobs)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad  (:)

!* Local variables

! Gradient test 
real (kind=jprb), target, allocatable :: zphys_p    (:,:)  
real (kind=jprb), target, allocatable :: zphys_ph   (:,:)
real (kind=jprb), target, allocatable :: zphys_t    (:,:)
real (kind=jprb), target, allocatable :: zphys_q    (:,:)
real (kind=jprb), target, allocatable :: zphys_cc   (:,:)
real (kind=jprb), target, allocatable :: zphys_cwc  (:,:)
real (kind=jprb), target, allocatable :: zphys_cic  (:,:)
real (kind=jprb), target, allocatable :: zphys_rfl  (:,:)
real (kind=jprb), target, allocatable :: zphys_sfl  (:,:)
real (kind=jprb), target, allocatable :: zphys_crfl (:,:)
real (kind=jprb), target, allocatable :: zphys_csfl (:,:)
real (kind=jprb), target, allocatable :: zphys_pfrc (:,:)
type (mwave_phys_type), allocatable   :: yl_mwave_phys_ad (:)
type (mwave_rad_type), allocatable    :: yl_mwave_rad (:)

! AMSU-A surface emissivity parameters
real(kind=jprb) :: zfreq(4), ze_ret(4), z_tb_err(4)
real(kind=jprb) :: zlpw, z_ice, z_orog
integer (kind=jpim)  :: id_sfc

integer (kind=jpim) :: i, ichan, ilev, jsat, inchan, ichan_grody

! Adjustment variables
real (kind=jprb) :: zhook_handle



!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_ad.intfb.h"
#include "mwave_emis.intfb.h"

if (lhook) call dr_hook ('MWAVE_SCREEN',0,zhook_handle)

! (1) Screening

!* Loop over active profiles
do i = 1, kobs

  jsat = yd_mwave_rad (i) % isat 

  !* set for active observations
  yd_mwave_rad (i) % screen(1:mwave_id(jsat) % nchannels) = ibset(0,mwave_active) 

  !* TB limits
  do ichan = 1, mwave_id(jsat) % nchannels
  if (yd_mwave_rad (i) % obs (ichan) == rmdi ) then
    yd_mwave_rad (i) % screen (ichan) = ibset (yd_mwave_rad (i) % screen (ichan), mwave_missing_tb)
  elseif (yd_mwave_rad (i) % obs (ichan) < -10.0_JPRB .or. yd_mwave_rad (i) % obs (ichan) > 350.0_JPRB) then
    yd_mwave_rad (i) % screen (ichan) = ibset (yd_mwave_rad (i) % screen (ichan), mwave_obs_tb)
    endif
  enddo

  !* Check important channels and if data is missing or bad, reject whole obs
  if ( mwave_id(jsat) % sensid == msensor_amsua ) then 

    ! AMSU-A: for observation error (1-2), sea-ice detection (1,2,3,15), snow scattering (5) 
    if (     (.not. mwave_ok( yd_mwave_rad (i) % screen (1 ))) &
      & .or. (.not. mwave_ok( yd_mwave_rad (i) % screen (2 ))) &
      & .or. (.not. mwave_ok( yd_mwave_rad (i) % screen (3 ))) &
      & .or. (.not. mwave_ok( yd_mwave_rad (i) % screen (5 ))) &
      & .or. (.not. mwave_ok( yd_mwave_rad (i) % screen (15))) ) then
      yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_missing)
    endif

  elseif (  mwave_id(jsat) % sensid == msensor_mhs ) then 
   
    ! MHS: for observation error (1-2), 
    if (     (.not. mwave_ok( yd_mwave_rad (i) % screen (mwave_id(jsat) % i91h))) &
      & .or. (.not. mwave_ok( yd_mwave_rad (i) % screen (mwave_id(jsat) % i150h)))) then 
      yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_missing)
    endif

  else

    ! Imagers: for observation error
    if ( .not. mwave_ok( yd_mwave_rad (i) % screen (mwave_id(jsat) % i37v) )) &
     & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_missing)
    if ( .not. mwave_ok( yd_mwave_rad (i) % screen (mwave_id(jsat) % i37h) )) &
     & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_missing)

  endif

  !* Check for negative q
  if (any (yd_mwave_phys (i) % q (1:klev) < 0.0_JPRB)) &
   & yd_mwave_rad  (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_negative_q)

  ! Classify surface type: land-ocean
  if ( (ldmwave_land) .and. (mwave_id(jsat) % obs_over_land) ) then

    ! Obs is considered over land if lsm > rmostly_land
    if ( (yd_mwave_phys (i) % lsm /= 0.0_JPRB) .and. (yd_mwave_phys (i) % lsm <= rmostly_land) ) then
      yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_coast)
    elseif (yd_mwave_phys (i) % lsm > rmostly_land) then
      yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_land)   
    else 
      yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_ocean)
    endif

  else

    ! mwave_coast here signifies coast OR land; both are unwanted
    if (yd_mwave_phys (i) % lsm /=  0.0_JPRB) &
      &  yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_coast)

  endif

  do ichan = 1, mwave_id(jsat) % nchannels
 
    ! Latitude check (only for imager/very low peaking channels)
    if ( mwave_id(jsat) % chantype(ichan) == mwave_chan_imager ) then

      if (abs (yd_mwave_rad (i) % lat) > (asin(rlimit_lat) * rdegrees) ) &
        & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_latitude)

    endif
 
    if ( .not. btest(yd_mwave_rad (i) % screen(1), mwave_land) ) then

      ! Obs over ocean

      ! Sea temperature check (but not for sounding channels)
      if ( mwave_id(jsat) % chantype(ichan) == mwave_chan_imager ) then
        if (yd_mwave_phys (i) % tsk < 274.0_JPRB) &
          & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_tsfc)
      endif

      ! Sea ice: a failure condition for some channels, but OK for others
      if (yd_mwave_phys (i) % sim /=  0.0_JPRB) then

        ! Don't ever assimilate imager channels over sea-ice
        if ( mwave_id(jsat) % chantype(ichan) == mwave_chan_imager ) then
          yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_ifs_sea_ice)
        endif

        ! Sounding channels 
        if ( mwave_id(jsat) % chantype(ichan) >= mwave_chan_trop ) then
          if( mwave_id(jsat) % obs_over_seaice ) then
            ! Assimilated with dynamic emissivity retrieval
            yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_sea_ice_assim)
          else
            ! Rejected
            yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_ifs_sea_ice)
          endif
        endif

      endif

    else

      ! * OBS OVER LAND
      if (.not. luse_tau_screening) then 

        ! SURFACE TEMP      
        if (yd_mwave_phys (i) % tsk < 278.0_JPRB) &
          & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_tsfc)

        ! OROGRAPHY
        z_orog = yd_mwave_phys (i) % orog / rg  !convert to metres

        ! SCREEN OUT OROGRAPHY FOR SURFACE SENSITIVE CHANNELS
        if (mwave_id(jsat) % chantype(ichan) == mwave_chan_imager) then
        
          if (z_orog > 800.0_JPRB) &
             & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_orog)

        endif

        if ( (z_orog > 1000.0_JPRB) .and. (ichan == mwave_id(jsat) % i183pm3) ) &
            & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_orog)

        if ( (z_orog > 1500.0_JPRB) .and. (ichan == mwave_id(jsat) % i183pm1) ) &
            & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_orog)
      endif

   endif 

  enddo 

enddo  ! OBS

! (2) Land or sea-ice emissivity computation according to instrument type set in mwave_setup
if ( mwave_id(jsat) % obs_over_land .or. mwave_id(jsat) % obs_over_seaice ) then

  !* calculate the surface emissivity
  call mwave_emis (kobs, klev, kmaxchannels, yd_mwave_phys, yd_mwave_rad)

  !* tausfc_clr has been stored within emis calculations
  if (luse_tau_screening) then 
    do i = 1, kobs
      if ( btest(yd_mwave_rad (i) % screen(1), mwave_land) ) then
        do ichan = 1, mwave_id(jsat) % nchannels
             if ( (yd_mwave_rad (i) % tausfc_clr(ichan) == rmdi) .or. (yd_mwave_rad (i) % tausfc_clr(ichan) > 0.01_JPRB) ) &
                & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_tau)
        enddo
      endif
    enddo
  endif

endif


do i = 1, kobs

  jsat = yd_mwave_rad (i) % isat 
  inchan = mwave_id(jsat) % nchannels

  if ( mwave_id(jsat) % sensid == msensor_amsua .and. abs(yd_mwave_rad (i) % lat) > 45.0_JPRB .and. &
        & .not. btest(yd_mwave_rad (i) % screen(1), mwave_land) ) then

    ! AMSU-A - check for sea-ice in observations and compute sea ice emissivity from them (as emis_mw_n.F90)
    ! (NB latitude restriction beacuse in tropical and midlat oceans this identifies deep 
    ! convection as sea-ice, which is undesirable)
    zfreq(1:4) = (/ yd_mwave_rad (i) % obs(1), yd_mwave_rad (i) % obs(2), &
               &    yd_mwave_rad (i) % obs(3), yd_mwave_rad (i) % obs(15) /)

    call amsu_sfc ( cos(yd_mwave_rad (i) % zenith * radians), nint(yd_mwave_phys (i) % lsm), &
               &    yd_mwave_phys (i) % tsk, zfreq, id_sfc, z_ice, zlpw, ze_ret, z_tb_err)       

    if( z_ice > 0.5_JPRB ) then 

      ! Snow over sea-ice surfaces and sea-ice border regions also included
      where( mwave_id(jsat) % chantype(1:inchan) <= mwave_chan_trop )
        yd_mwave_rad (i) % screen (1:inchan) = ibset (yd_mwave_rad (i) % screen(1:inchan), mwave_obs_sea_ice)
      endwhere

    endif
  endif

  ! Further emissivity assignments - AJGDB - tidy all the emissivity assignment
  do ichan = 1, mwave_id(jsat) % nchannels

    if( btest(yd_mwave_rad (i) % screen(ichan),  mwave_obs_sea_ice) ) then

      ! AMSU-A specific sea-ice processing
      if (z_ice > 0.5_JPRB) then

        ! Use Grody sea-ice / snow surface emissivity estimate
        select case (ichan)
          case (1)
            ichan_grody=1
          case (2)
            ichan_grody=2
          case (3:14)
            ichan_grody=3
          case (15)
            ichan_grody=4
          case default
            ichan_grody=1
        end select
        yd_mwave_rad (i) % emis_rtin (ichan) = ze_ret(ichan_grody)

      else

        ! "Open ocean" - force RTTOV to compute sea surface emissivity   
        ! AJGDB for consistency with clear-sky behaviour, but should actually deal with fractional ice...   
        yd_mwave_rad (i) % emis_rtin (ichan) = rmwave_no_emis

      endif

    elseif( btest(yd_mwave_rad (i) % screen(ichan),  mwave_ifs_sea_ice) ) then 

      if (yd_mwave_phys (i) % sim > 0.5_JPRB) then 
        ! Use a default sea ice emissivity
        yd_mwave_rad (i) % emis_rtin (ichan)   = 0.97_JPRB
      else
        ! "Open ocean" - force RTTOV to compute sea surface emissivity   
        yd_mwave_rad (i) % emis_rtin (ichan) = rmwave_no_emis
      endif

    elseif ( (.not. btest(yd_mwave_rad (i) % screen(ichan), mwave_land)) .and. &
        &    (.not. btest(yd_mwave_rad (i) % screen(ichan), mwave_sea_ice_assim)) ) then

      ! Open ocean - force RTTOV to compute surface emissivity      
      yd_mwave_rad (i) % emis_rtin (ichan) = rmwave_no_emis

    endif
  enddo
enddo

! (3) Call forward operator

call mwave_obsop (kobs, klev, kmaxchannels, yd_mwave_phys, yd_mwave_rad)

! (4) Apply sensitivity test using gradient norm

if (ldmwave_sens) then  

  allocate( zphys_p   (kobs,klev), zphys_ph  (kobs,klev+1) ) 
  allocate( zphys_t   (kobs,klev), zphys_q   (kobs,klev) )
  allocate( zphys_cc  (kobs,klev), zphys_cwc (kobs,klev) ) 
  allocate( zphys_cic (kobs,klev), zphys_rfl (kobs,klev) )
  allocate( zphys_sfl (kobs,klev), zphys_crfl(kobs,klev) ) 
  allocate( zphys_csfl(kobs,klev), zphys_pfrc(kobs,klev) )
  allocate( yl_mwave_phys_ad (kobs), yl_mwave_rad (kobs) )

  do i = 1, kobs
    yl_mwave_phys_ad (i) % nlevels   = klev
    yl_mwave_phys_ad (i) % p   => zphys_p   (i,:)
    yl_mwave_phys_ad (i) % ph  => zphys_ph  (i,:)
    yl_mwave_phys_ad (i) % t   => zphys_t   (i,:)
    yl_mwave_phys_ad (i) % q   => zphys_q   (i,:)
    yl_mwave_phys_ad (i) % rfl => zphys_rfl (i,:)
    yl_mwave_phys_ad (i) % sfl => zphys_sfl (i,:)
    yl_mwave_phys_ad (i) % crfl=> zphys_crfl(i,:)
    yl_mwave_phys_ad (i) % csfl=> zphys_csfl(i,:)
    yl_mwave_phys_ad (i) % cwc => zphys_cwc (i,:)
    yl_mwave_phys_ad (i) % cic => zphys_cic (i,:)
    yl_mwave_phys_ad (i) % cc  => zphys_cc  (i,:)
    yl_mwave_phys_ad (i) % pfrc=> zphys_pfrc(i,:)
  enddo

  do i = 1, kobs

    yl_mwave_rad (i) % screen(:) = 0

    !* Nominal channel's unified perturbation      
    yl_mwave_rad (i) % ad (1:kmaxchannels) = 0.0_JPRB       
    yl_mwave_rad (i) % ad (mwave_id(jsat) % nchan_sens) = 1.0_JPRB      
    yl_mwave_rad (i) % grad_norm (:)    = 0.0_JPRB    
    yl_mwave_rad (i) % screen(:)        = yd_mwave_rad (i) % screen(:)
    yl_mwave_rad (i) % emis_rtin(:)     = yd_mwave_rad (i) % emis_rtin(:)
    yl_mwave_rad (i) % zenith           = yd_mwave_rad (i) % zenith

    !* Initialization      
    yl_mwave_phys_ad (i) % u10 = 0.0_JPRB 
    yl_mwave_phys_ad (i) % v10 = 0.0_JPRB 
    yl_mwave_phys_ad (i) % t2m = 0.0_JPRB 
    yl_mwave_phys_ad (i) % q2m = 0.0_JPRB 
    yl_mwave_phys_ad (i) % tsk = 0.0_JPRB 
    yl_mwave_phys_ad (i) % lsm = 0.0_JPRB 

    yl_mwave_phys_ad (i) % p  (1:klev)   = 0.0_JPRB 
    yl_mwave_phys_ad (i) % ph (1:klev+1) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % t  (1:klev)   = 0.0_JPRB 
    yl_mwave_phys_ad (i) % q  (1:klev)   = 0.0_JPRB 

    yl_mwave_phys_ad (i) % rfl (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % sfl (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % crfl(1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % csfl(1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % cwc (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % cic (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % cc  (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (i) % pfrc(1:klev) = 0.0_JPRB 

  enddo

  !* Call AD    
  call mwave_obsop_ad (kobs, klev, kmaxchannels, 0, yd_mwave_phys, yl_mwave_phys_ad, yl_mwave_rad) 

  do i = 1, kobs

    jsat = yd_mwave_rad (i) % isat 

    !* Sum up norm of gradients scaled with state dependent 'variability'
    if (mwave_ok_a1( yd_mwave_rad (i) % screen(1:mwave_id(jsat) % nchannels) )) then  

        !* Surface contribution
      yl_mwave_rad (i) % grad_norm (1) = yl_mwave_phys_ad (i) % u10 * yl_mwave_phys_ad (i) % u10 & 
        & * yd_mwave_phys    (i) % u10 * yd_mwave_phys    (i) % u10 * 0.04 &
        & + yl_mwave_phys_ad (i) % v10 * yl_mwave_phys_ad (i) % v10 &
        & * yd_mwave_phys    (i) % v10 * yd_mwave_phys    (i) % v10 * 0.04

      yl_mwave_rad (i) % grad_norm (2) = yl_mwave_phys_ad (i) % tsk * yl_mwave_phys_ad (i) % tsk &
        & * yd_mwave_phys    (i) % tsk * yd_mwave_phys    (i) % tsk

      !* Atmospheric contribution
      do ilev = 1, klev
        yl_mwave_rad (i) % grad_norm (3) = yl_mwave_rad (i) % grad_norm (3) &
         & + yl_mwave_phys_ad (i) % t   (ilev) * yl_mwave_phys_ad (i) % t   (ilev) &
         & * yd_mwave_phys    (i) % t   (ilev) * yd_mwave_phys    (i) % t   (ilev)    
        yl_mwave_rad (i) % grad_norm (4) = yl_mwave_rad (i) % grad_norm (4) &
         & + yl_mwave_phys_ad (i) % q   (ilev) * yl_mwave_phys_ad (i) % q   (ilev) &
         & * yd_mwave_phys    (i) % q   (ilev) * yd_mwave_phys    (i) % q   (ilev) * 0.010
        yl_mwave_rad (i) % grad_norm (5) = yl_mwave_rad (i) % grad_norm (5) &
         & + yl_mwave_phys_ad (i) % rfl (ilev) * yl_mwave_phys_ad (i) % rfl (ilev) &
         & * yd_mwave_phys    (i) % rfl (ilev) * yd_mwave_phys    (i) % rfl (ilev) * 0.025  
        yl_mwave_rad (i) % grad_norm (6) = yl_mwave_rad (i) % grad_norm (6) &
         & + yl_mwave_phys_ad (i) % sfl (ilev) * yl_mwave_phys_ad (i) % sfl (ilev) &
         & * yd_mwave_phys    (i) % sfl (ilev) * yd_mwave_phys    (i) % sfl (ilev) * 0.025  
        yl_mwave_rad (i) % grad_norm (7) = yl_mwave_rad (i) % grad_norm (7) &
         & + yl_mwave_phys_ad (i) % cwc (ilev) * yl_mwave_phys_ad (i) % cwc (ilev) &
         & * yd_mwave_phys    (i) % cwc (ilev) * yd_mwave_phys    (i) % cwc (ilev) * 0.025
        yl_mwave_rad (i) % grad_norm (8) = yl_mwave_rad (i) % grad_norm (8) &
         & + yl_mwave_phys_ad (i) % cic (ilev) * yl_mwave_phys_ad (i) % cic (ilev) &
         & * yd_mwave_phys    (i) % cic (ilev) * yd_mwave_phys    (i) % cic (ilev) * 0.025 
        yl_mwave_rad (i) % grad_norm (9) = yl_mwave_rad (i) % grad_norm (9) &
         & + yl_mwave_phys_ad (i) % cc  (ilev) * yl_mwave_phys_ad (i) % cc  (ilev) &
         & * yd_mwave_phys    (i) % cc  (ilev) * yd_mwave_phys    (i) % cc  (ilev) * 0.040
      enddo

      yd_mwave_rad (i) % grad_norm (:) = yl_mwave_rad (i) % grad_norm (:)

    endif
  enddo

  deallocate( zphys_p, zphys_ph, zphys_t, zphys_q)
  deallocate( zphys_cc, zphys_cwc, zphys_cic, zphys_rfl)
  deallocate( zphys_sfl, zphys_crfl, zphys_csfl, zphys_pfrc)
  deallocate( yl_mwave_phys_ad, yl_mwave_rad)

endif

if (lhook) call dr_hook ('MWAVE_SCREEN',1,zhook_handle)

end subroutine mwave_screen
