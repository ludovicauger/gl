subroutine mwave_setup (knproc, kmyproc, kerror, kfile_id, ksatgrp_dim, knrtchannels)

!**** Set up coefficients, constants, namelist for
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Read RT-coeff files
!     2. Read Namelist

!     MWAVE_SETUP is called from RTSETUP

!     Modifications:

!     A. Geer       14-Apr-2008   Extension to mulitple sensors
!     A. Geer       23-Sep-2008   Deal with variable zenith angles; ajoint calc cutoffs
!     A. Geer        7-May-2009   Hack for SSMIS mie table missing channels 21-24
!     A. Geer       10-Jun-2009   Discover indices of channels at 19 and 37 GHz.
!     AJG / WB      10-Nov-2009   Discover channel wavenumber   
!     F. Karbou     16-Dec-2009   add ldmwave_land for land surface emissivity estimation.
!     A. Geer       21-Sep-2010   All-sky AMSU-A
!     A. Geer       13-Dec-2012   Remove snow scaling; add possibility of ICA in trajectories
!     F. Baordo     01-Feb-2013   SSMIS F17 obs over land introduced
!     A. Geer       04-Oct-2013   MHS; obs over sea-ice
!     A. Geer       10-Feb-2014   Optional M. Kazumori azimuth scheme
!     C. Lupu       19-Nov-2014   Updates to sensors and platform lists from rttov_consts
!     N. Bormann    03-Jun-2014   ATMS all-sky
!     H. Lawrence   20-Jun-2014   Add MWHS2 (allsky)
!     A. Geer       06-Oct-2014   Land/sea-ice for all SSMIS (activate F18)
!     A. Geer       16-Dec-2014   More generic treatment of cloud-proxy computation

!**** Modules
use yomlun,   only: nulout, nulnam

!* kind     
use parkind1, only: jpim, jprb
use yomhook,  only: lhook, dr_hook

use yommwave, only: rlimit_sd, rlimit_lat, ldmwave_test, &
  & n_satsens, mwave_id, rlimit_obs_err, &
  & rsplit_obs_err, ldmwave_land, nica_number, emis_from_retrieval_and_atlas, &
  & idemis_assign, rlimit_si, luse_tau_screening, ldmwave_seaice, ldrevised_azimuth, &
  & cprox_type_p37, cprox_type_lwp, cprox_type_si 
use parmwave, only: nmax_chan
use yomsats,  only: satgrp_table
use rttov_const,  only: inst_id_amsre, inst_id_amsr2, &
  & inst_id_amsua, inst_id_amsub, inst_id_mhs, inst_id_atms, &
  & inst_id_gmi, inst_id_ssmis, inst_id_mwhs2, platform_id_eos
use yomcoctp, only: nssmi

implicit none      

integer (kind=jpim), intent ( in) :: kmyproc
integer (kind=jpim), intent ( in) :: knproc
integer (kind=jpim), intent ( in) :: kfile_id
integer (kind=jpim), intent ( in) :: ksatgrp_dim
integer (kind=jpim), intent ( in) :: knrtchannels(ksatgrp_dim)
integer (kind=jpim), intent (out) :: kerror

real (kind=jprb), allocatable :: zsats_ch_cwn(:,:)
real (kind=jprb)    :: zhook_handle
integer (kind=jpim) :: isat, ind_sat(ksatgrp_dim), isurface_screening

#include "abor1.intfb.h"  
#include "posnam.intfb.h"  
#include "mwave_read_sat_error.intfb.h"
#include "nammwave.nam.h"

if (lhook) call dr_hook ('MWAVE_SETUP',0,zhook_handle)

!* Set default constants
rlimit_sd        = 10000.0_JPRB
rlimit_lat       = 0.866_JPRB

rlimit_obs_err   = 80.0_JPRB

rsplit_obs_err   = 1.0_JPRB

nica_number      = 1

ldmwave_test     = .false.
ldmwave_land     = .false.
ldmwave_seaice   = .false.
ldrevised_azimuth = .false.
idemis_assign    = emis_from_retrieval_and_atlas
rlimit_si        = 20.0_JPRB
luse_tau_screening = .false.

!* Read Namelist
call posnam (nulnam,'NAMMWAVE')
read (nulnam,NAMMWAVE)
 
write (nulout,*) ' Namelist entries'
write (nulout,*) ' Gridpoint-Obs. max. dist.:    ', rlimit_sd                   
write (nulout,*) ' SIN(Latitude) limit:          ', rlimit_lat                     
write (nulout,*) ' Obs error computation limit:  ', rlimit_obs_err     
write (nulout,*) ' Error fraction given to obs:  ', rsplit_obs_err                           
write (nulout,*) ' Number of columns in ICA (traj only): ', nica_number                                                   
write (nulout,*) ' Linearity/adjoint test:       ', ldmwave_test
write (nulout,*) ' Assimilation over land surface', ldmwave_land
write (nulout,*) ' Assimilation over sea-ice     ', ldmwave_seaice
write (nulout,*) ' Emissivity over land assignment type (0=Ret 1=Atlas 2=Ret&Atlas else=Const): ', idemis_assign
write (nulout,*) ' Scattering index limit over land (screen out obs if greater than): ', rlimit_si
isurface_screening = 0
if (luse_tau_screening) then
  isurface_screening = 1
endif
write (nulout,*) ' Surface screening over land (0=orography 1=tau): ', isurface_screening
write (nulout,*) ' M. Kazumori revised ocean emis vs. azimuth', ldrevised_azimuth
 
!* Look for satellites requiring all-sky radiance processing
n_satsens=0
do isat=1,ksatgrp_dim
  if( satgrp_table(isat)%codetype == nssmi .and. &
    & satgrp_table(isat)%rtseries /= -9) then
    n_satsens          = n_satsens + 1
    ind_sat(n_satsens) = isat
  endif
enddo

if ( n_satsens == 0 ) then
  !* No data for all-sky processing
  if (lhook) call dr_hook ('MWAVE_SETUP',1,zhook_handle)
  return
endif

allocate( mwave_id(n_satsens) )

do isat=1,n_satsens

  ! Save satellite info in our own private table 
  mwave_id(isat) % satgrp    = ind_sat(isat)                            ! Index in satgrp table
  mwave_id(isat) % bufr_id   = satgrp_table( ind_sat(isat) ) % bufrid   ! Sat BUFR ID, eg F08=241
  mwave_id(isat) % satseries = satgrp_table( ind_sat(isat) ) % rtseries ! Sat series. eg noaa=1, dmsp=2
  mwave_id(isat) % satid     = satgrp_table( ind_sat(isat) ) % rtid     ! Platform num. eg noaa17=17, f15=15
  mwave_id(isat) % sensid    = satgrp_table( ind_sat(isat) ) % sensor   ! Sensor num., eg ssmi=6, amsua=3
  mwave_id(isat) % nchannels = knrtchannels( ind_sat(isat) )            ! number of channels 
  mwave_id(isat) % obs_over_land  = .false.                             ! obs over land available for a sensor
  mwave_id(isat) % obs_over_seaice= .false.                             ! obs over sea-ice available for a sensor
   
  if (mwave_id(isat) % sensid == inst_id_amsre) then

    ! A fix to set number of channels to 12 (was 14)
    ! Channels 11 and 12 are missing due to a bug (ask Niels Borman)
    ! and set to RMDI in the observation data.
    ! Channels 13 and 14 are ...where?
    mwave_id (isat) % nchannels = 12 

  endif

  if (mwave_id(isat) % satseries == platform_id_eos) then
  
    ! Fix for EOS-AQUA (AMSU-A and AMSR-E) to get correct platform number.
    mwave_id (isat) % satid = 2  
  
  endif

  if ( mwave_id(isat) % sensid == inst_id_amsua .or. &
    &  mwave_id(isat) % sensid == inst_id_amsub .or. &
    &  mwave_id(isat) % sensid == inst_id_atms  .or. &
    &  mwave_id(isat) % sensid == inst_id_mhs   .or. &
    &  mwave_id(isat) % sensid == inst_id_mwhs2 ) then

    ! With variable zenith angles and strong sensitivity to temperature
    ! interpolation, sounders must be treated in observation space
    ! (i.e. one R/T sim per observation)
    mwave_id (isat) % lgridpoint = .false. 

    if ( mwave_id(isat) % sensid == inst_id_amsua ) then
      mwave_id (isat) % cprox_type_ocean = cprox_type_lwp
      mwave_id (isat) % cprox_type_land  = -1
    else
      mwave_id (isat) % cprox_type_ocean = cprox_type_si
      mwave_id (isat) % cprox_type_land  = cprox_type_si
    endif

  else

    ! Conical sounders have constant zenith angles and can be
    ! treated in grid-point space (i.e. one R/T sim per grid point, 
    ! which is much faster in the lower resolution minimisations)
    mwave_id (isat) % lgridpoint = .true.  

    ! All imagers (so far) have v/h 37 GHz channels for identifying cloud over ocean
    mwave_id (isat) % cprox_type_ocean = cprox_type_p37
    mwave_id (isat) % cprox_type_land  = cprox_type_si

  endif

  ! Allow observations over land and sea-ice
  if( (mwave_id(isat) % sensid == inst_id_ssmis) .or. (mwave_id(isat) % sensid == inst_id_mhs) &
    & .or. (mwave_id(isat) % sensid == inst_id_mwhs2) .or. (mwave_id(isat) % sensid == inst_id_atms)) then 
    if ( ldmwave_land )   mwave_id(isat) % obs_over_land   = .true.  
    if ( ldmwave_seaice ) mwave_id(isat) % obs_over_seaice = .true.  
  endif

  ! Get observation errors from a data file
  call mwave_read_sat_error( mwave_id(isat), kfile_id)

enddo    

!* Read RTTOV clear-sky/scattering coefficients and get indices
!* of some useful channels. 
kerror = 0
allocate(zsats_ch_cwn(n_satsens,nmax_chan))

call mwave_get_rtcoeff (knproc, kmyproc, kerror, kfile_id, &
  & n_satsens, nmax_chan, mwave_id(:) % satseries, mwave_id(:) % satid, mwave_id(:) % sensid, &
  & mwave_id(:) % i19v, mwave_id(:) % i19h, mwave_id(:) % i22v, mwave_id(:) % i37v, mwave_id(:) % i37h, &
  & mwave_id(:) % i50v, mwave_id(:) % i50h, mwave_id(:) % i91v, mwave_id(:) % i91h, mwave_id(:) % i150h, &
  & zsats_ch_cwn)

! Channel numbers for 183 GHz channels, where it's not easy to determine the +/- frequency from the rtcoef files.
do isat=1,n_satsens

  mwave_id(isat) % i183pm7    = -1  
  mwave_id(isat) % i183pm4_5  = -1
  mwave_id(isat) % i183pm3    = -1
  mwave_id(isat) % i183pm1_8  = -1 
  mwave_id(isat) % i183pm1    = -1 

  if (mwave_id(isat) % sensid == inst_id_ssmis) then

    mwave_id(isat) % i183pm7  = 9  
    mwave_id(isat) % i183pm4_5 = -1
    mwave_id(isat) % i183pm3  = 10
    mwave_id(isat) % i183pm1_8 = -1
    mwave_id(isat) % i183pm1  = 11 

  elseif (mwave_id(isat) % sensid == inst_id_mhs) then

    mwave_id(isat) % i183pm7  = 5 
    mwave_id(isat) % i183pm4_5 = -1
    mwave_id(isat) % i183pm3  = 4
    mwave_id(isat) % i183pm1_8 = -1
    mwave_id(isat) % i183pm1  = 3 

  elseif (mwave_id(isat) % sensid == inst_id_atms) then

    mwave_id(isat) % i183pm7   = 18
    mwave_id(isat) % i183pm4_5 = 19
    mwave_id(isat) % i183pm3   = 20
    mwave_id(isat) % i183pm1_8 = 21
    mwave_id(isat) % i183pm1   = 22

  elseif (mwave_id(isat) % sensid == inst_id_mwhs2) then

    mwave_id(isat) % i183pm7    = 15
    mwave_id(isat) % i183pm4_5  = 14
    mwave_id(isat) % i183pm3    = 13
    mwave_id(isat) % i183pm1_8  = 12 
    mwave_id(isat) % i183pm1    = 11 

  endif

enddo
  
if (kerror  /= 0) call abor1 ('MWAVE_SETUP: MWAVE_GET_RTCOEFF PROBLEM')
write (nulout,*) 'MWAVE_SETUP: DONE MWAVE_GET_RTCOEFF'

! now copy 2d array of channel cwns into mwave_id structure.
do isat=1,n_satsens 
  mwave_id(isat) % rcwn (:) = zsats_ch_cwn (isat,:)
enddo

deallocate(zsats_ch_cwn)

if (lhook) call dr_hook ('MWAVE_SETUP',1,zhook_handle)

end subroutine mwave_setup
