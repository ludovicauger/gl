subroutine mwave_obsop (kstart, kend, kproma, klev, kmaxchannels, &  ! in    : dimensions       
                      & yd_mwave_phys_fw, yd_mwave_rad)              ! in/out: 2d/3d fields, FW

!**** Observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call RTTOV-interface of observation operator

!     MWAVE_OBSOP is called from CALLPAR (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!     21-Nov-2007     A. Geer   RTTOV9 compatible
!     16-Apr-2008    Alan Geer  Extension to multiple sensors
!     23-Sep-2008    Alan Geer  Initialisations now done in ec_phys; code is now
!                               diffable with ad and tl versions.

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, mwave_id, n_satsens, &
                  & mwave_active, mwave_negative_q, mwave_land   
use parmwave, only: rmissing_angle
use yomcst  , only: rg, rd, rpi

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev, kmaxchannels

type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kproma)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (kproma, n_satsens)

!* OTHER
integer (kind=jpim) :: iprof, inprof, i, jsat, inchan, ilev
integer (kind=jpim), dimension (kproma) :: jprof

real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_fw
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_fw, zphys_sfl_fw
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_fw, zphys_cic_fw , zphys_cc_fw
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_fw  , zphys_t_fw   , zphys_q_fw
real    (kind=jprb), dimension (kproma)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kproma)        :: zphys_lsm, zphys_tsfc_fw, zphys_lat, zphys_elevation
real    (kind=jprb), dimension (kproma)        :: zrad_zen

real    (kind=jprb), dimension (kproma,kmaxchannels) :: zrad_tb_fw
real    (kind=jprb), dimension (kproma)              :: zcfrac
real    (kind=jprb), dimension (klev) :: zdp, zdlnp, zdz, zrhoair_rain, zrhoair_snow
real    (kind=jprb) :: zconv_rain (2), zconv_snow (2)

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
!#include "mwave_obsop_rttov.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP',0,zhook_handle)

!* Loop over all satellite/sensor combinations
do jsat = 1, n_satsens

  call mwave_share_rtcoeff (zconv_rain, zconv_snow, jsat) 

  inchan = mwave_id (jsat) % nchannels

  !* Extract active profiles
  inprof    = 0
  jprof (:) = 0

  do i = kstart, kend

    !* Re-check land-sea contamination (resolution dependent) and for negative q after screening
    if (yd_mwave_phys_fw (i) % lsm /= 0.0_JPRB) &
      & yd_mwave_rad (i,jsat) % screen = ibset (yd_mwave_rad (i,jsat) % screen, mwave_land)
    if (any (yd_mwave_phys_fw (i) % q (1:klev) < 0.0_JPRB)) &
      & yd_mwave_rad (i,jsat) % screen = ibset (yd_mwave_rad (i,jsat) % screen, mwave_negative_q)

    if (yd_mwave_rad (i,jsat) % screen == mwave_active) then 
      inprof = inprof + 1
      jprof (inprof) = i

      zphys_p_fw    (inprof,1:klev)   = yd_mwave_phys_fw (i) % p   (1:klev)
      zphys_ph_fw   (inprof,1:klev+1) = yd_mwave_phys_fw (i) % ph  (1:klev+1)
      zphys_t_fw    (inprof,1:klev)   = yd_mwave_phys_fw (i) % t   (1:klev) 
      zphys_q_fw    (inprof,1:klev)   = yd_mwave_phys_fw (i) % q   (1:klev) 

      zphys_rfl_fw  (inprof,1:klev)   = yd_mwave_phys_fw (i) % rfl (1:klev) 
      zphys_sfl_fw  (inprof,1:klev)   = yd_mwave_phys_fw (i) % sfl (1:klev) 
      zphys_cwc_fw  (inprof,1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev) 
      zphys_cic_fw  (inprof,1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev) 
      zphys_cc_fw   (inprof,1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)

      zphys_t2m_fw  (inprof) = yd_mwave_phys_fw (i) % t2m
      zphys_q2m_fw  (inprof) = yd_mwave_phys_fw (i) % q2m
      zphys_u10_fw  (inprof) = yd_mwave_phys_fw (i) % u10
      zphys_v10_fw  (inprof) = yd_mwave_phys_fw (i) % v10
      zphys_tsfc_fw (inprof) = yd_mwave_phys_fw (i) % tsk 

      zphys_lsm     (inprof) = yd_mwave_phys_fw (i) % lsm
      zphys_lat     (inprof) = asin( yd_mwave_phys_fw (i) % slat ) * 180.0_JPRB / rpi
      zphys_elevation (inprof) = yd_mwave_phys_fw (i) % orog ! metres

      if ( yd_mwave_rad (i,jsat) % zenith /= rmissing_angle ) then 
        ! Zenith angle available from observation data
        zrad_zen (inprof) = yd_mwave_rad (i,jsat) % zenith
      else
        ! Fixed zenith angle (SSM/I, SSMIS, AMSR-E)
        zrad_zen (inprof) = mwave_id (jsat) % zenith
      endif

      !* Calculate condensate paths for diagnostics and obs error
      zdlnp (1) = 0.0_JPRB
      do ilev = 1, klev
        zdp (ilev) = yd_mwave_phys_fw (i) % ph (ilev+1) - yd_mwave_phys_fw (i) % ph (ilev)
        if (ilev > 1) zdlnp (ilev) = log (yd_mwave_phys_fw (i) % ph (ilev+1) / yd_mwave_phys_fw (i) % ph (ilev))  
        zdz (ilev) = yd_mwave_phys_fw (i) % t (ilev) * zdlnp (ilev) * rd / rg 
      enddo 

      yd_mwave_rad (i,jsat) % diag (1) = yd_mwave_phys_fw (i) % rfl (klev)
      yd_mwave_rad (i,jsat) % diag (2) = yd_mwave_phys_fw (i) % sfl (klev)
      yd_mwave_rad (i,jsat) % diag (3) = sum (yd_mwave_phys_fw (i) % q   (1:klev) * zdp / rg)
      yd_mwave_rad (i,jsat) % diag (4) = sum (yd_mwave_phys_fw (i) % cwc (1:klev) * zdp / rg)
      yd_mwave_rad (i,jsat) % diag (5) = sum (yd_mwave_phys_fw (i) % cic (1:klev) * zdp / rg)
   
      zrhoair_rain (:) = 0.0_JPRB
      zrhoair_snow (:) = 0.0_JPRB
      
      where (yd_mwave_phys_fw (i) % rfl (1:klev) > 0.0_JPRB) &
        & zrhoair_rain (1:klev) = 0.001_jprb * ((zconv_rain (1) * yd_mwave_phys_fw (i) % rfl (1:klev)) ** zconv_rain (2))
      where (yd_mwave_phys_fw (i) % sfl (1:klev) > 0.0_JPRB) &
        & zrhoair_snow (1:klev) = 0.001_jprb * ((zconv_snow (1) * yd_mwave_phys_fw (i) % sfl (1:klev)) ** zconv_snow (2))
      
      yd_mwave_rad (i,jsat) % diag (6) = sum (zdz (1:klev) * zrhoair_rain (1:klev))
      yd_mwave_rad (i,jsat) % diag (7) = sum (zdz (1:klev) * zrhoair_snow (1:klev))

      ! Calculate observation error
      yd_mwave_rad (i,jsat) % oerr (1:inchan) = mwave_id(jsat) % robs_err_clr (1:inchan) &
        & + (mwave_id(jsat) % robs_err_cld (1:inchan) - mwave_id(jsat) % robs_err_clr (1:inchan)) &
        & * sum (yd_mwave_rad (i,jsat) % diag (4:7))

      where (yd_mwave_rad (i,jsat) % oerr (1:inchan) < mwave_id(jsat) % robs_err_clr (1:inchan)) &
           & yd_mwave_rad (i,jsat) % oerr (1:inchan) = mwave_id(jsat) % robs_err_clr (1:inchan)
      where (yd_mwave_rad (i,jsat) % oerr (1:inchan) > mwave_id(jsat) % robs_err_cld (1:inchan)) &
           & yd_mwave_rad (i,jsat) % oerr (1:inchan) = mwave_id(jsat) % robs_err_cld (1:inchan)

    endif
  enddo                          

  if (inprof > 0) then

    !* RTTOV-SCATT
    call mwave_obsop_rttov (klev, inprof, &  ! in: levels, profiles
      &  inchan                           , &  ! in: channels
      &  jsat                             , &  ! in: satellite/sensor index
      &  zphys_p_fw    (1:inprof,:)       , &  ! in: pressure
      &  zphys_ph_fw   (1:inprof,:)       , &  ! in: pressure half levels
      &  zphys_t_fw    (1:inprof,:)       , &  ! in: temperature
      &  zphys_q_fw    (1:inprof,:)       , &  ! in: spec. humidity
      &  zphys_rfl_fw  (1:inprof,:)       , &  ! in: rain flux 
      &  zphys_sfl_fw  (1:inprof,:)       , &  ! in: snow flux
      &  zphys_cwc_fw  (1:inprof,:)       , &  ! in: cloud water content 
      &  zphys_cic_fw  (1:inprof,:)       , &  ! in: cloud ice content 
      &  zphys_cc_fw   (1:inprof,:)       , &  ! in: cloud coverage    
      &  zphys_t2m_fw  (1:inprof)         , &  ! in: 2m-temperature
      &  zphys_q2m_fw  (1:inprof)         , &  ! in: 2m-spec. humdity                            
      &  zphys_u10_fw  (1:inprof)         , &  ! in: 10m-u windspeed
      &  zphys_v10_fw  (1:inprof)         , &  ! in: 10m-v windspeed
      &  zphys_tsfc_fw (1:inprof)         , &  ! in: skin temperature
      &  zphys_lsm     (1:inprof)         , &  ! in: land fraction
      &  zphys_lat     (1:inprof)         , &  ! in: latitude (degrees)
      &  zphys_elevation (1:inprof)       , &  ! in: surface elevation (m)
      &  zrad_zen      (1:inprof)         , &  ! in: satellite zenith angle
      &  zrad_tb_fw    (1:inprof,:)       , &  ! out: TB's
      &  zcfrac        (1:inprof))             ! out: cloud frac (forward only diagnostic)

    !* Restore to kproma-array                     
    do iprof = 1, inprof
      i = jprof (iprof)

      yd_mwave_rad (i,jsat) % fw (1:inchan) = zrad_tb_fw (iprof,1:inchan)
      yd_mwave_rad (i,jsat) % diag (8)      = zcfrac     (iprof)

    enddo
  endif

enddo

if (lhook) call dr_hook ('MWAVE_OBSOP',1,zhook_handle) 

end subroutine mwave_obsop
