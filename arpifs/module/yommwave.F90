!**** Emissivity assignments for MWHS2 over land and sea-ice 

!     ECMWF 2007

!     Modifications:
!     15-Dec-2014      H. Lawrence    Blend linear and quadratic error models   
!     16-Dec-2015      A. Geer        Keep track of how the cloud proxy variable is made

module yommwave
      
use parkind1, only: jpim, jprb
use parmwave, only: nmwave_diag, nmwave_p, nmwave_gnrm, nmax_chan
use rttov_const  , only: inst_id_amsua, inst_id_mhs, inst_id_mwhs2, inst_id_atms
use yomancs  , only: radians

implicit none

save

real    (kind=jprb) :: rlimit_sd   ! obs-grid search distance limit  [m]
real    (kind=jprb) :: rlimit_lat  ! upper sin(latitude) limit       []

real    (kind=jprb) :: rlimit_obs_err ! max obs. err. for which to compute gradients [K]

real (kind=jprb) :: rsplit_obs_err ! proportion of error model allocated to obs or fg []

! There is the possibility of using the indepedent column approximation (ICA) in RTTOV-SCATT
! in the direct model, but not TL or AD. The idea is to improve the outer loop trajectory.
! nica_number should normally be set to 1, indicating no ICA and just standard cloud overlap, 
! but otherwise set this to the number of independent columns required. The recommended 
! minimum is 20, given that otherwise it would be impossible to properly represent
! the 5% precipitation fraction associated with convection.
integer (kind=jpim) :: nica_number 
integer (kind=jpim) :: idemis_assign  ! emissivity assign type

logical             :: ldmwave_test
logical             :: ldmwave_land
logical             :: ldmwave_seaice
real    (kind=jprb) :: rlimit_si    ! SI limit screen out obs if si > rlimit_si
logical             :: luse_tau_screening
logical             :: ldrevised_azimuth

integer (kind=jpim) :: n_satsens = 0            ! Number of satellites being processed
integer (kind=jpim) :: ichan_sens               ! Number of satellites being processed

type mwave_phys_type
  integer (kind=jpim) :: nlevels                ! number of atmospheric levels

  real    (kind=jprb), pointer :: p   (:)       ! full-level model pressure (hPa)
  real    (kind=jprb), pointer :: ph  (:)       ! half-level model pressure (hPa)
  real    (kind=jprb), pointer :: t   (:)       ! temperature (K)
  real    (kind=jprb), pointer :: z   (:)       ! geopotential (m2/(s2))
  real    (kind=jprb), pointer :: q   (:)       ! specific humidity (kg/kg)
  real    (kind=jprb), pointer :: rfl (:)      ! stratiform rain flux (kg/(m2))
  real    (kind=jprb), pointer :: sfl (:)      ! stratiform snow flux (kg/(m2))
  real    (kind=jprb), pointer :: crfl (:)      ! convective rain flux (kg/(m2))
  real    (kind=jprb), pointer :: csfl (:)      ! convective snow flux (kg/(m2))
  real    (kind=jprb), pointer :: cwc (:)       ! cloud liquid water mixing ratio (kg/kg)
  real    (kind=jprb), pointer :: cic (:)       ! ice water mixing ratio (kg/kg)
  real    (kind=jprb), pointer :: cc  (:)       ! cloud cover (0-1)
  real    (kind=jprb), pointer :: pfrc (:)      ! stratiform precip fraction (0-1)

  real    (kind=jprb), pointer :: u10           ! 10m wind speed, u (m/s)
  real    (kind=jprb), pointer :: v10           ! 10m wind speed, v (m/s)
  real    (kind=jprb), pointer :: t2m           ! 2m temperature (K)
  real    (kind=jprb), pointer :: q2m           ! 2m specific humidity (kg/kg)
  real    (kind=jprb), pointer :: tsk           ! skin temperature (K)
  real    (kind=jprb), pointer :: lsm           ! land-sea mask ()
  real    (kind=jprb), pointer :: sim           ! sea-ice mask ()
  real    (kind=jprb), pointer :: orog          ! surface elevation (m * gravity g)
end type mwave_phys_type  

type mwave_rad_type
  integer (kind=jpim) :: screen (nmax_chan)     ! screening flag
  integer (kind=jpim) :: isat                   ! index into mwave_ids table of sat/sensors

  real    (kind=jprb) :: diag (nmwave_diag)     ! diagnostic output     
  real    (kind=jprb) :: cprox (nmwave_p)       ! cloud proxy for obs error   
  real    (kind=jprb) :: landsi (nmwave_p)      ! scattering index over land

  real    (kind=jprb) :: zenith                 ! satellite zenith angle (degrees)
  real    (kind=jprb) :: azimuth                ! satellite azimuth angle (degrees,clockwise from N)
  real    (kind=jprb) :: nvang                  ! satellite nadir view angle (degrees)
  integer (kind=jpim) :: scanpos                ! satellite scan position 
  integer (kind=jpim) :: obtime                 ! observation time (HHMMSS) 
  real    (kind=jprb) :: lat                    ! observation latitude (degrees)
  real    (kind=jprb) :: lon                    ! observation longitude (degrees)

  integer (kind=jpim) :: mapomm                 ! mapping index to access GOM arrays
  integer (kind=jpim) :: jrof                   ! model gridpoint index
  integer (kind=jpim) :: proc                   ! PE associated with that gridpoint
  integer (kind=jpim) :: varbc_ix (nmax_chan)   ! VarBC index

  integer (kind=jpim) :: tbcloud                ! Cloud / rain test bitfield

  real    (kind=jprb) :: obs  (nmax_chan)       ! observed radiances (K)
  real    (kind=jprb) :: bias (nmax_chan)       ! VarBC-predicted bias (K)
  real    (kind=jprb) :: fw   (nmax_chan)       ! modelled radiances, forward (K)
  real    (kind=jprb) :: clr  (nmax_chan)       ! modelled radiances, clear (K)
  real    (kind=jprb) :: tl   (nmax_chan)       ! modelled radiances, perturbation (K/?)
  real    (kind=jprb) :: ad   (nmax_chan)       ! modelled radiances, gradient (?)
  real    (kind=jprb) :: oerr (nmax_chan)       ! observation error (K)

  real    (kind=jprb) :: jacobian_peak (nmax_chan) ! peak pressure of weighting function (Pa)
  real    (kind=jprb) :: jacobian_hpeak (nmax_chan)! half-width of weighting function (Pa)

! add entrees for emissivity
  real    (kind=jprb) :: emis_rtin(nmax_chan)             ! emissivity rttov in
  real    (kind=jprb) :: emis_rtout(nmax_chan)            ! emissivity rttov out 
  real    (kind=jprb) :: emis_rtret(nmax_chan)            ! emissivity retrieved over land 
  real    (kind=jprb) :: emis_atlas(nmax_chan)            ! emissivity from TELSEM atlas
  real    (kind=jprb) :: tausfc_clr(nmax_chan)            ! trasmittance from surface clear column

end type mwave_rad_type  

type mwave_ids
  integer (kind=jpim) :: satgrp    ! index in satgrp table
  integer (kind=jpim) :: bufr_id   ! satellite buffer ID e.g., 241=F08, 249=SSMIS, etc.
  integer (kind=jpim) :: satseries ! satellite series number.  e.g., NOAA=1, DMSP=2, etc.
  integer (kind=jpim) :: satid     ! satellite platform ID.  e.g. NOAA-17=17, F-15=15.
  integer (kind=jpim) :: sensid    ! Sensor ID.  e.g., SSMI=6, TMI=9, AMSUA=3.
  integer (kind=jpim) :: nchannels ! No of channels on sensor.  E.g., SSMI=7, AMSUB=5.
  logical             :: obs_over_land ! Trigger obs over land available for a sensor
  logical             :: obs_over_seaice ! Trigger obs over sea-ice available for a sensor
  logical             :: lgridpoint ! Trigger for grid-point or per-obs processing
  integer (kind=jpim) :: cprox_type_land  ! Type of cloud-proxy (37 GHz, LWP, SI...)
  integer (kind=jpim) :: cprox_type_ocean !
  integer (kind=jpim) :: i19v, i19h, i22v, i37v, i37h, i50v, i50h, i91v, i91h, i150h, & ! channel indices 
   &                     i183pm1, i183pm1_8, i183pm3, i183pm4_5, i183pm7

  real    (kind=jprb) :: rtot_err_clr(nmax_chan) ! Total error by channel (clear sky)  [K]
  real    (kind=jprb) :: rtot_err_cld(nmax_chan) ! Total error by channel (cloud/rain) [K]
  real    (kind=jprb) :: rtot_err_si_clr(nmax_chan) ! Total error by channel (low scattering index area)  [K]
  real    (kind=jprb) :: rtot_err_si_cld(nmax_chan) ! Total error by channel (high scattering index area) [K]
  real    (kind=jprb) :: rfg_err_clr (nmax_chan) ! FG error estimate in 'clear'  skies [K]
  real    (kind=jprb) :: rcprox_clr  (nmax_chan) ! Definition of `clear'  
  real    (kind=jprb) :: rcprox_cld  (nmax_chan) ! Definition of `cloudy' 
  real    (kind=jprb) :: si_clr  (nmax_chan)     ! Scattering index definition of `low scattering'  
  real    (kind=jprb) :: si_cld  (nmax_chan)     ! Scattering index definition of `hig scattering'  
  real    (kind=jprb) :: rcwn        (nmax_chan) ! Central wavenmuber of channel [cm-1]
  real    (kind=jprb) :: beta_sea  (nmax_chan)   ! linear or quadratic error model over sea (=1 quad =0 lin)
  real    (kind=jprb) :: beta_land  (nmax_chan)  ! linear or quadratic error model over land (=1 quad =0 lin)
  integer (kind=jpim) :: chantype    (nmax_chan) ! Channel classification (see below)
end type mwave_ids

type (mwave_ids), allocatable :: mwave_id (:)  ! Sensor Information Array

! Cloud proxy type - needs to be computed in different ways, depending on the instrument
integer (kind=jpim), parameter :: &
 & cprox_type_p37 = 0, &
 & cprox_type_lwp = 1, &
 & cprox_type_si  = 2

! Emissivity over land assignment classification
integer (kind=jpim), parameter :: &
 & emis_from_retrieval = 0,           & ! from emissivity retrieved only
 & emis_from_atlas     = 1,           & ! from emissivity atlas only only
 & emis_from_retrieval_and_atlas = 2    ! from emissivity retrieved or from atlas where emis retrieved failed

! Channel classification
integer (kind=jpim), parameter :: &
 & mwave_chan_imager   = 0 , & ! Has surface sensitivity
 & mwave_chan_trop     = 1 , & ! Tropospheric, without much surface sensitivity
 & mwave_chan_lostrat  = 2 , & ! Lower stratospheric (perhaps cloud influence in tropics)
 & mwave_chan_midatmos = 3     ! Pure middle atmospheric channels (no cloud influence)

! Status code bitfield.  
integer (kind=jpim), parameter :: &
 & mwave_active        = 0 , & ! Observation active if only this bit set
 & mwave_obs_tb        = 1 , & ! Observed TB out of bounds
 & mwave_negative_q    = 2 , & ! Negative Q in model profile
 & mwave_tsfc          = 3 , & ! Surface T < 274K in model
 & mwave_land          = 4 , & ! Land in model
 & mwave_ifs_sea_ice   = 5 , & ! Sea ice in model (as a failure condition)
 & mwave_latitude      = 6 , & ! Latitude outside bounds
 & mwave_no_obs        = 7 , & ! No obs for this grid point (grid point space only)
 & mwave_orog          = 8 , & ! Orography over land
 & mwave_obs_sea_ice   = 9 , & ! Sea ice in observations (AMSU-A only; this is a failure)
 & mwave_passive       = 10, & ! Passive monitoring (== fail(EXPERIMENTAL))
 & mwave_missing       = 11, & ! Whole obs rejected if any 'important' channels are bad
 & mwave_no_grid       = 12, & ! No grid point for this obs
 & mwave_cold_sector   = 13, & ! Winter cold sectors: model has too little water cloud
 & mwave_excess_snow   = 14, & ! RTTOV-SCATT is way too responsive to snow at higher freq.
 & mwave_missing_tb    = 15, & ! Observation value is missing (=RMDI)
 & mwave_contaminated  = 16, & ! When the once-per-gridpoint R/T paradigm fails
 & mwave_new_cold_sector = 17,&! Winter cold sectors: model has too much water cloud
 & mwave_last_timestep   = 18, & ! Last timestep, when the TL/AD gp model doesn't run
 & mwave_ocean           = 20, & ! Ocean in model
 & mwave_coast           = 21, & ! lsm in model not in agreement with land/ocean assimilation
 & mwave_em_ret_failure  = 22, & ! land emissivity retrieval failure
 & mwave_excess_si       = 23, & ! SI over land too big
 & mwave_tau             = 24, & ! Transmittance screening over land
 & mwave_sea_ice_assim   = 25, & ! Sea-ice surface type being assimilated
 & mwave_snow_assim      = 26    ! Possible-snow surface type being assimilated

! Signalling flags don't indicate a failure
integer (kind=jpim), parameter :: signalling = &
 &   ibset(0,mwave_active) + ibset(0,mwave_passive)  &
 & + ibset(0,mwave_ocean)  + ibset(0,mwave_land)     &
 & + ibset(0,mwave_sea_ice_assim) + ibset(0,mwave_snow_assim)

! The following list of "non-serious errors" are ones for which we would
! still like to calculate FG and analysis departures, for monitoring purposes.
integer (kind=jpim), parameter :: notserious = signalling &
 & + ibset(0,mwave_cold_sector) + ibset(0,mwave_excess_snow) &
 & + ibset(0,mwave_latitude)    + ibset(0,mwave_contaminated) &
 & + ibset(0,mwave_ifs_sea_ice) + ibset(0,mwave_obs_sea_ice) &
 & + ibset(0,mwave_tsfc)        + ibset(0,mwave_new_cold_sector) &
 & + ibset(0,mwave_orog)        + ibset(0,mwave_excess_si)       &
 & + ibset(0,mwave_tau)

! The following list contains statuses for which no departures should be
! calculated, but which should not cause rejection of the whole
! observation
integer (kind=jpim), parameter :: norejectobs = &
 &   ibset(0,mwave_missing_tb ) + ibset(0,mwave_em_ret_failure ) &
 & + ibset(0,mwave_no_obs     ) + ibset(0,mwave_obs_tb     ) 

! Cloud and rain tests bitfield. The record is partitioned as follows:

! Bits | 32  ...         16 | 15  ...          0 |
!      |     analysis       |     first guess    |

! Each individual record (analysis or first guess) looks like this:

! Bits |  >3       | 3 to 2                    | 1 to 0                        |
!      |  spare    | rain test (37v-37h < 40K) | cloud test (LWP > 0.01 kgm-2) |

! And each two-bit test field looks like this:

!  Model    Observation   Binary    Decimal    Meaning in contingency table

!  True       True          11         3       Hit
!  True       False         10         2       False alarm
!  False      True          01         1       Miss
!  False      False         00         0       Correct negative

! Note that the observational information is the same for both analysis and FG.

integer (kind=jpim), parameter :: cldbit_shift = 16 
integer (kind=jpim), parameter :: cldbit_cloud = 0 
integer (kind=jpim), parameter :: cldbit_rain  = 2
 
! ---------------------------------------------------------------------

contains
 
! ---------------------------------------------------------------------

function mwave_ok (kstatus) 

! Test status flag to see if observation is OK to process.
! Function works for scalar
     
integer (kind=jpim), intent (in) :: kstatus

integer (kind=jpim) :: inot_signalling
logical             :: mwave_ok

inot_signalling = not( signalling )
mwave_ok = iand( kstatus, inot_signalling) == 0 

end function mwave_ok 

! ---------------------------------------------------------------------

function mwave_ok_a1 (kstatus) 

! Test status flag to see if any observation in a 1D array
! is OK to process.
       
integer (kind=jpim), dimension(:), intent (in) :: kstatus

integer (kind=jpim) :: inot_signalling
logical             :: mwave_ok_a1

inot_signalling = not( signalling )
mwave_ok_a1 = any( iand( kstatus, inot_signalling) == 0 )

end function mwave_ok_a1 

! ---------------------------------------------------------------------

! NB - F95 allows an "elemental" function which would replace
! the pairs above with a single one able to handle scalars and
! all array shapes/sizes

! ---------------------------------------------------------------------

function mwave_serious (kstatus) 

! Test status flag to see if observation has "serious" errors. 
! No FG departure should be computed in these cases.
     
integer (kind=jpim), intent (in) :: kstatus
logical                          :: mwave_serious

integer (kind=jpim) :: iserious_mask

iserious_mask  = not( notserious )
mwave_serious = iand(kstatus, iserious_mask) /= 0 
 
end function mwave_serious 

! ---------------------------------------------------------------------

function mwave_rejectobs (kstatus) 

! Test status flag to see if observation has errors in one channel
! that should cause rejection of the whole observation.
     
integer (kind=jpim), intent (in) :: kstatus
logical                          :: mwave_rejectobs

integer (kind=jpim) :: irejectobs_mask

irejectobs_mask  = not(ior(notserious,norejectobs)) 
mwave_rejectobs = iand(kstatus, irejectobs_mask) /= 0 
 
end function mwave_rejectobs 

! ---------------------------------------------------------------------

function mwave_ok_a3 (klen, kobs, yd_mwave_rad) 

! Test status flag to see if any observation is OK to process.
! Function works for 3 dimensional "array" created by checking
! the screening flag for the used part of yd_mwave_rad structure

integer (kind=jpim)   , intent (in) :: klen, kobs
type (mwave_rad_type) , intent (in) :: yd_mwave_rad(klen)       
logical              :: mwave_ok_a3

integer (kind=jpim) :: i

mwave_ok_a3 = .false.

do i = 1, kobs
  mwave_ok_a3 = mwave_ok_a3 .or. mwave_ok_a1( &
    & yd_mwave_rad(i) % screen(1:mwave_id(yd_mwave_rad(i) % isat) % nchannels))
enddo

end function mwave_ok_a3

! ---------------------------------------------------------------------

function mwave_error_model (pcprox, ksat, kch, pzenith, ldobs, ldland) 

! This function returns an estimate of the background or observation error, 
! in observation space.
!
! Our starting point is what we can estimate easily: the total error, i.e
! (obs - FG) error. To describe how this varies with changing cloud and
! rain amounts, we parametrise this as a function of 37GHz polarisation
! difference (an average of FG and obs, to prevent sampling bias). 
! The clear sky error is our baseline, and we arbritrarily assign (usually) 
! 1K of this to the background and the rest to the observations. On top of 
! this, the cloudy error is allocated proportionally either to obs or 
! background.

real(kind=jprb),    intent(in) :: pcprox ! Mean cloud/clr proxy
integer(kind=jpim), intent(in) :: ksat  ! Satellite number in mwave_id table
integer(kind=jpim), intent(in) :: kch   ! Channel
real(kind=jprb),    intent(in) :: pzenith ! Zenith angle (used for AMSU-A only)
logical,            intent(in) :: ldobs  ! .true. = return obs error ; .false. = fg error
logical, optional,  intent(in) :: ldland  ! .true. = if obs are over land
real(kind=jprb)                :: mwave_error_model ! Error [K]

real(kind=jprb) :: zclr_tot, zcld_tot, zclr_cprox, zcld_cprox, zbeta
real(kind=jprb) :: zremains, ztot_err, zerr_lin, zerr_quad
real(kind=jprb) :: zclr_obs, zclr_fg,  zcld_obs, zcld_fg
real(kind=jprb) :: zscale, zcprox_sq
real(kind=jprb) :: zeps
logical         :: llobsoverland


zeps = 1e-6_JPRB

llobsoverland = .false.
if (present(ldland)) then
   llobsoverland = ldland
endif

! OVER OCEAN: Total error, as a function of P37 or LWP, based on our model.
! OVER LAND:  Total error, as a function of SCATTERING INDEX
! For mhs or mwhs2 as a quadratic function of "Ocean SI"

if (llobsoverland) then 
  zclr_tot   = mwave_id (ksat) % rtot_err_si_clr(kch)
  zcld_tot   = mwave_id (ksat) % rtot_err_si_cld(kch) 
  zclr_cprox = mwave_id (ksat) % si_clr(kch)
  zcld_cprox = mwave_id (ksat) % si_cld(kch)
  zbeta      = mwave_id (ksat) % beta_land(kch)
else  
zclr_tot = mwave_id (ksat) % rtot_err_clr(kch)
zcld_tot = mwave_id (ksat) % rtot_err_cld(kch) 
zclr_cprox = mwave_id (ksat) % rcprox_clr(kch)
zcld_cprox = mwave_id (ksat) % rcprox_cld(kch)
  zbeta      = mwave_id (ksat) % beta_sea(kch)
endif

if( zcld_cprox /= zclr_cprox ) then 


  zcprox_sq = max(pcprox - zclr_cprox,0.0_JPRB)**2
  zerr_quad = zclr_tot + zcprox_sq*(zcld_tot - zclr_tot)/(zcld_cprox-zclr_cprox)**2
  zerr_lin = ( (zclr_cprox - pcprox) * zcld_tot + (pcprox - zcld_cprox) * zclr_tot ) &
         & / (zclr_cprox - zcld_cprox)

  if(zbeta > (1_JPRB - zeps)) then
    
    ! quadratic error model
    ztot_err = zerr_quad


  elseif(zbeta < zeps) then

  ! Usual picewise linear model for error 
    ztot_err = zerr_lin

  else

    ! mixture of linear and quadratic error model
    ztot_err = zbeta*zerr_quad + (1_JPRB - zbeta)*zerr_lin

  endif

  else
    ! Protection against divide by zero
    if (pcprox > zclr_cprox) then
      ztot_err = zcld_tot
    else
      ztot_err = zclr_tot
    endif
  endif



ztot_err = min(ztot_err, zcld_tot)
ztot_err = max(ztot_err, zclr_tot)

! Clear sky FG & obs errors (not rescaled in AMSU-A case)
zclr_fg  = mwave_id (ksat) % rfg_err_clr(kch)
zclr_obs = sqrt( max(zclr_tot**2 - zclr_fg**2, 0.0_jprb))

! Additional contribution from cloudy sky FG & obs errors is split
! between FG and obs 
zremains = max( ztot_err**2 - zclr_fg**2 - zclr_obs**2, 0.0_jprb )
zcld_fg  = sqrt( (1.0_jprb - rsplit_obs_err) * zremains )
zcld_obs = sqrt(             rsplit_obs_err  * zremains )

! Current FG & obs errors
zcld_fg  = sqrt(  zclr_fg**2 +  zcld_fg**2 )
zcld_obs = sqrt( zclr_obs**2 + zcld_obs**2 )

! AMSU-A - certain channels have strong cross-scan variation of
! FG departures. Rescale if necessary.
if (mwave_id (ksat) % sensid == inst_id_amsua) then
  zscale = mwave_amsua_scale(kch,pzenith)
  zcld_fg  = zcld_fg  * zscale 
  zcld_obs = zcld_obs * zscale     
endif

! Return calculated error to the user
if (ldobs) then
  mwave_error_model = zcld_obs
else
  mwave_error_model = zcld_fg
endif

end function mwave_error_model 

! ---------------------------------------------------------------------

function mwave_getsat (kbufr_id, ksensor_id) 

! This function returns the index of a satellite/sensor combination
! inside our own private table (mwave_id)

integer (kind=jpim), intent(in) :: kbufr_id, ksensor_id
integer (kind=jpim) :: mwave_getsat, i

mwave_getsat = -1
do i=1, n_satsens 
  if( kbufr_id   == mwave_id(i) % bufr_id .and. &
   &  ksensor_id == mwave_id(i) % sensid) then
    mwave_getsat = i
    exit
  endif
enddo

end function mwave_getsat

! ---------------------------------------------------------------------

function mwave_amsua_scale (kch, pzenith) 

! This function returns a scaling factor for AMSU-A observation
! error appropriate to a particular zenith angle (applicable to
! channels 3 and 4 only)

integer (kind=jpim), intent(in) :: kch
real    (kind=jprb), intent(in) :: pzenith
real    (kind=jprb) :: mwave_amsua_scale

real    (kind=jprb) :: zbeta

if (kch == 3) then 
  zbeta = 1.25_JPRB
elseif (kch == 4) then 
  zbeta = 2.00_JPRB
else
  zbeta = 0.00_JPRB
endif  

mwave_amsua_scale = 0.3_JPRB &
                & + 0.7_JPRB * exp( -0.5_JPRB * (zbeta * radians * pzenith) ** 2 )

end function mwave_amsua_scale

! ---------------------------------------------------------------------

end module yommwave
