subroutine mwave_screen (kobs, klev, kmaxchannels, &   ! in    : dimensions        
 & kuse, &                                      ! in    : obs to be processed   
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

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_id, rlimit_lat, mwave_phys_type, mwave_rad_type, &
 & ldmwave_sens, n_satsens, mwave_missing, &
 & mwave_obs_tb,  mwave_negative_q, mwave_tsfc, mwave_land, &
 & mwave_ifs_sea_ice, mwave_obs_sea_ice, mwave_latitude, mwave_active, &
 & mwave_ok, mwave_ok_a1, &
 & mwave_missing_tb, ldmwave_land, &
 & mwave_chan_imager, mwave_chan_trop   
use parmwave, only: rmwave_no_emis
use yomtvrad, only: msensor_amsua
use yomancs,  only: rmdi, radians

implicit none

!* Common variables
integer (kind=jpim), intent (in)       :: kobs, klev, kmaxchannels
integer (kind=jpim), intent (in)       :: kuse(kobs)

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
integer (kind=jpim), allocatable      :: iall       (:)

! AMSU-A surface emissivity parameters
real(kind=jprb) :: zfreq(4), ze_ret(4), z_tb_err(4)
real(kind=jprb) :: zlpw, z_ice
integer (kind=jpim)  :: id_sfc

integer (kind=jpim) :: i, j, ichan, ilev, jsat, inchan

! Adjustment variables
real (kind=jprb) :: zhook_handle

!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_ad.intfb.h"
#include "mwave_emis.intfb.h"

if (lhook) call dr_hook ('MWAVE_SCREEN',0,zhook_handle)

! (1) Screening

!* Loop over active profiles
do j = 1, kobs
  i    = kuse(j)
  jsat = yd_mwave_rad (i) % isat 

  ! set for active observations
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

  else

    ! Imagers: for observation error
    if ( .not. mwave_ok( yd_mwave_rad (i) % screen (mwave_id(jsat) % i37v) )) &
     & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_missing)
    if ( .not. mwave_ok( yd_mwave_rad (i) % screen (mwave_id(jsat) % i37h) )) &
     & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_missing)

  endif

  !* Check for negative q
  if (any (yd_mwave_phys (j) % q (1:klev) < 0.0_JPRB)) &
   & yd_mwave_rad  (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_negative_q)

  if (.not. ldmwave_land) then
    if (yd_mwave_phys (j) % lsm /=  0.0_JPRB) &
     & yd_mwave_rad (i) % screen(:) = ibset (yd_mwave_rad (i) % screen(:), mwave_land)
  endif

  do ichan = 1, mwave_id(jsat) % nchannels
    if ( mwave_id(jsat) % chantype(ichan) == mwave_chan_imager ) then

      ! Sea temperature and latitude checks (but not for sounding channels)
      if (yd_mwave_phys (j) % tsk < 274.0_JPRB) &
        & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_tsfc)
      if (abs (yd_mwave_phys (j) % slat) > rlimit_lat) &
        & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_latitude)

    endif
    if ( mwave_id(jsat) % chantype(ichan) <= mwave_chan_trop ) then

      ! Sea ice check (but not for sounding channels in lower strat and upwards)
      if (yd_mwave_phys (j) % sim /=  0.0_JPRB) &
        & yd_mwave_rad (i) % screen(ichan) = ibset (yd_mwave_rad (i) % screen(ichan), mwave_ifs_sea_ice)

    endif
  enddo
enddo  ! i-loop

! (2) Emissivity computation

if (ldmwave_land) then

 !* calculate the surface emissivity
  call mwave_emis (kobs, klev, kmaxchannels, kuse, yd_mwave_phys, yd_mwave_rad)

endif

do j = 1, kobs
  i    = kuse(j)
  jsat = yd_mwave_rad (i) % isat 
  inchan = mwave_id(jsat) % nchannels

  if ( mwave_id(jsat) % sensid == msensor_amsua .and. abs(yd_mwave_rad (i) % lat) > 45.0_JPRB .and. &
        & .not. btest(yd_mwave_rad (i) % screen(1), mwave_land) ) then

    ! AMSU-A - check for sea-ice in observations and compute sea ice emissivity from them (as emis_mw_n.F90)
    ! (NB latitude restriction beacuse in tropical and midlat oceans this identifies deep 
    ! convection as sea-ice, which is undesirable)
    zfreq(1:4) = (/ yd_mwave_rad (i) % obs(1), yd_mwave_rad (i) % obs(2), &
               &    yd_mwave_rad (i) % obs(3), yd_mwave_rad (i) % obs(15) /)

    call amsu_sfc ( cos(yd_mwave_rad (i) % zenith * radians), nint(yd_mwave_phys (j) % lsm), &
               &    yd_mwave_phys (j) % tsk, zfreq, id_sfc, z_ice, zlpw, ze_ret, z_tb_err)       

    if( z_ice > 0.5_JPRB ) then 

      ! Snow over sea-ice surfaces and sea-ice border regions also included
      where( mwave_id(jsat) % chantype(1:inchan) <= mwave_chan_trop )
        yd_mwave_rad (i) % screen (1:inchan) = ibset (yd_mwave_rad (i) % screen(1:inchan), mwave_obs_sea_ice)
      endwhere

    endif
  endif

  if( btest(yd_mwave_rad (i) % screen(1),  mwave_obs_sea_ice) ) then

    if (z_ice > 0.5_JPRB) then
      ! Use Grody sea-ice / snow surface emissivity estimate
      yd_mwave_rad (i) % pers1 (1)    = ze_ret(1)
      yd_mwave_rad (i) % pers1 (2)    = ze_ret(2)
      yd_mwave_rad (i) % pers1 (3:14) = ze_ret(3)
      yd_mwave_rad (i) % pers1 (15)   = ze_ret(4)
    else
      ! "Open ocean" - force RTTOV to compute sea surface emissivity   
      ! AJGDB for consistency with clear-sky behaviour, but should actually deal with fractional ice...   
      yd_mwave_rad (i) % pers1 (:) = rmwave_no_emis
    endif

  elseif( btest(yd_mwave_rad (i) % screen(1),  mwave_ifs_sea_ice) ) then 

    if (yd_mwave_phys (j) % sim > 0.5_JPRB) then 
      ! Use a default sea ice emissivity
      yd_mwave_rad (i) % pers1 (:)   = 0.97_JPRB
    else
      ! "Open ocean" - force RTTOV to compute sea surface emissivity   
      yd_mwave_rad (i) % pers1 (:) = rmwave_no_emis
    endif

  elseif ( .not. btest(yd_mwave_rad (i) % screen(1), mwave_land) ) then

    ! Open ocean - force RTTOV to compute surface emissivity      
    yd_mwave_rad (i) % pers1 (:) = rmwave_no_emis

  endif
enddo

! (3) Call forward operator

call mwave_obsop (kobs, klev, kmaxchannels, kuse, yd_mwave_phys, yd_mwave_rad)

! (4) Apply sensitivity test using gradient norm

if (ldmwave_sens) then  

  allocate( zphys_p   (kobs,klev), zphys_ph  (kobs,klev+1) ) 
  allocate( zphys_t   (kobs,klev), zphys_q   (kobs,klev) )
  allocate( zphys_cc  (kobs,klev), zphys_cwc (kobs,klev) ) 
  allocate( zphys_cic (kobs,klev), zphys_rfl (kobs,klev) )
  allocate( zphys_sfl (kobs,klev), zphys_crfl(kobs,klev) ) 
  allocate( zphys_csfl(kobs,klev), zphys_pfrc(kobs,klev) )
  allocate( yl_mwave_phys_ad (kobs), yl_mwave_rad (kobs), iall (kobs) )

  do j = 1, kobs
    yl_mwave_phys_ad (j) % nlevels   = klev
    yl_mwave_phys_ad (j) % p   => zphys_p   (j,:)
    yl_mwave_phys_ad (j) % ph  => zphys_ph  (j,:)
    yl_mwave_phys_ad (j) % t   => zphys_t   (j,:)
    yl_mwave_phys_ad (j) % q   => zphys_q   (j,:)
    yl_mwave_phys_ad (j) % rfl => zphys_rfl (j,:)
    yl_mwave_phys_ad (j) % sfl => zphys_sfl (j,:)
    yl_mwave_phys_ad (j) % crfl=> zphys_crfl(j,:)
    yl_mwave_phys_ad (j) % csfl=> zphys_csfl(j,:)
    yl_mwave_phys_ad (j) % cwc => zphys_cwc (j,:)
    yl_mwave_phys_ad (j) % cic => zphys_cic (j,:)
    yl_mwave_phys_ad (j) % cc  => zphys_cc  (j,:)
    yl_mwave_phys_ad (j) % pfrc=> zphys_pfrc(j,:)
  enddo

  do j = 1, kobs
    i = kuse(j)

    iall(j) = j

    yl_mwave_rad (j) % screen(:) = 0

    !* Nominal channel's unified perturbation      
    yl_mwave_rad (j) % ad (1:kmaxchannels) = 0.0_JPRB       
    yl_mwave_rad (j) % ad (mwave_id(jsat) % nchan_sens) = 1.0_JPRB      
    yl_mwave_rad (j) % grad_norm (:)    = 0.0_JPRB    
    yl_mwave_rad (j) % screen(:)        = yd_mwave_rad (i) % screen(:)
    yl_mwave_rad (j) % pers1(:)         = yd_mwave_rad (i) % pers1(:)
    yl_mwave_rad (j) % zenith           = yd_mwave_rad (i) % zenith

    !* Initialization      
    yl_mwave_phys_ad (j) % u10 = 0.0_JPRB 
    yl_mwave_phys_ad (j) % v10 = 0.0_JPRB 
    yl_mwave_phys_ad (j) % t2m = 0.0_JPRB 
    yl_mwave_phys_ad (j) % q2m = 0.0_JPRB 
    yl_mwave_phys_ad (j) % tsk = 0.0_JPRB 
    yl_mwave_phys_ad (j) % lsm = 0.0_JPRB 

    yl_mwave_phys_ad (j) % p  (1:klev)   = 0.0_JPRB 
    yl_mwave_phys_ad (j) % ph (1:klev+1) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % t  (1:klev)   = 0.0_JPRB 
    yl_mwave_phys_ad (j) % q  (1:klev)   = 0.0_JPRB 

    yl_mwave_phys_ad (j) % rfl (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % sfl (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % crfl(1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % csfl(1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % cwc (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % cic (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % cc  (1:klev) = 0.0_JPRB 
    yl_mwave_phys_ad (j) % pfrc(1:klev) = 0.0_JPRB 

  enddo

  !* Call AD    
  call mwave_obsop_ad (kobs, klev, kmaxchannels, iall, 0, yd_mwave_phys, yl_mwave_phys_ad, yl_mwave_rad) 

  do j = 1, kobs
    i = kuse(j)
    jsat = yd_mwave_rad (i) % isat 

    !* Sum up norm of gradients scaled with state dependent 'variability'
    if (mwave_ok_a1( yd_mwave_rad (i) % screen(1:mwave_id(jsat) % nchannels) )) then  

        !* Surface contribution
      yl_mwave_rad (i) % grad_norm (1) = yl_mwave_phys_ad (j) % u10 * yl_mwave_phys_ad (j) % u10 & 
        & * yd_mwave_phys    (j) % u10 * yd_mwave_phys    (j) % u10 * 0.04 &
        & + yl_mwave_phys_ad (j) % v10 * yl_mwave_phys_ad (j) % v10 &
        & * yd_mwave_phys    (j) % v10 * yd_mwave_phys    (j) % v10 * 0.04

      yl_mwave_rad (i) % grad_norm (2) = yl_mwave_phys_ad (j) % tsk * yl_mwave_phys_ad (j) % tsk &
        & * yd_mwave_phys    (j) % tsk * yd_mwave_phys    (j) % tsk

      !* Atmospheric contribution
      do ilev = 1, klev
        yl_mwave_rad (i) % grad_norm (3) = yl_mwave_rad (i) % grad_norm (3) &
         & + yl_mwave_phys_ad (j) % t   (ilev) * yl_mwave_phys_ad (j) % t   (ilev) &
         & * yd_mwave_phys    (j) % t   (ilev) * yd_mwave_phys    (j) % t   (ilev)    
        yl_mwave_rad (i) % grad_norm (4) = yl_mwave_rad (i) % grad_norm (4) &
         & + yl_mwave_phys_ad (j) % q   (ilev) * yl_mwave_phys_ad (j) % q   (ilev) &
         & * yd_mwave_phys    (j) % q   (ilev) * yd_mwave_phys    (j) % q   (ilev) * 0.010
        yl_mwave_rad (i) % grad_norm (5) = yl_mwave_rad (i) % grad_norm (5) &
         & + yl_mwave_phys_ad (j) % rfl (ilev) * yl_mwave_phys_ad (j) % rfl (ilev) &
         & * yd_mwave_phys    (j) % rfl (ilev) * yd_mwave_phys    (j) % rfl (ilev) * 0.025  
        yl_mwave_rad (i) % grad_norm (6) = yl_mwave_rad (i) % grad_norm (6) &
         & + yl_mwave_phys_ad (j) % sfl (ilev) * yl_mwave_phys_ad (j) % sfl (ilev) &
         & * yd_mwave_phys    (j) % sfl (ilev) * yd_mwave_phys    (j) % sfl (ilev) * 0.025  
        yl_mwave_rad (i) % grad_norm (7) = yl_mwave_rad (i) % grad_norm (7) &
         & + yl_mwave_phys_ad (j) % cwc (ilev) * yl_mwave_phys_ad (j) % cwc (ilev) &
         & * yd_mwave_phys    (j) % cwc (ilev) * yd_mwave_phys    (j) % cwc (ilev) * 0.025
        yl_mwave_rad (i) % grad_norm (8) = yl_mwave_rad (i) % grad_norm (8) &
         & + yl_mwave_phys_ad (j) % cic (ilev) * yl_mwave_phys_ad (j) % cic (ilev) &
         & * yd_mwave_phys    (j) % cic (ilev) * yd_mwave_phys    (j) % cic (ilev) * 0.025 
        yl_mwave_rad (i) % grad_norm (9) = yl_mwave_rad (i) % grad_norm (9) &
         & + yl_mwave_phys_ad (j) % cc  (ilev) * yl_mwave_phys_ad (j) % cc  (ilev) &
         & * yd_mwave_phys    (j) % cc  (ilev) * yd_mwave_phys    (j) % cc  (ilev) * 0.040
      enddo

      yd_mwave_rad (i) % grad_norm (:) = yl_mwave_rad (i) % grad_norm (:)

    endif
  enddo

  deallocate( zphys_p, zphys_ph, zphys_t, zphys_q)
  deallocate( zphys_cc, zphys_cwc, zphys_cic, zphys_rfl)
  deallocate( zphys_sfl, zphys_crfl, zphys_csfl, zphys_pfrc)
  deallocate( yl_mwave_phys_ad, yl_mwave_rad, iall)

endif

if (lhook) call dr_hook ('MWAVE_SCREEN',1,zhook_handle)

end subroutine mwave_screen
