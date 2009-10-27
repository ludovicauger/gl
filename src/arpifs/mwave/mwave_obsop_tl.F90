subroutine mwave_obsop_tl (kstart, kend, kproma, klev, kmaxchannels, &        ! in: dimensions        
                        &  yd_mwave_phys_fw, yd_mwave_phys_tl, yd_mwave_rad)  ! in/out: 2d/3d fields, FW/TL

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


!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, mwave_id, mwave_active, &
                  & mwave_negative_q, mwave_land, n_satsens, rlimit_obs_err, &
                  & ldmwave_test   
use parmwave, only: rmissing_angle
use yomcst  , only: rg, rd, rpi

implicit none
          
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev, kmaxchannels

type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kproma), yd_mwave_phys_tl (kproma)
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
             
real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_tl  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_tl, zphys_sfl_tl  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_tl, zphys_cic_tl , zphys_cc_tl
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_tl  , zphys_t_tl   , zphys_q_tl  
real    (kind=jprb), dimension (kproma)        :: zphys_u10_tl, zphys_v10_tl , zphys_t2m_tl , zphys_q2m_tl
real    (kind=jprb), dimension (kproma)        :: zphys_tsfc_tl
             
real    (kind=jprb), dimension (kproma,kmaxchannels) :: zrad_tb_fw, zrad_tb_tl

real    (kind=jprb), dimension (klev) :: zdp, zdlnp, zdz, zrhoair_rain, zrhoair_snow
real    (kind=jprb) :: zconv_rain (2), zconv_snow (2)

logical :: lluse_channel(kproma,kmaxchannels)

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
!#include "mwave_obsop_rttov_tl.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',0,zhook_handle)

!* Loop over all satellite/sensor combinations
do jsat = 1, n_satsens

  lluse_channel(:,:) = .false.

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

      zphys_p_tl    (inprof,1:klev)   = yd_mwave_phys_tl (i) % p   (1:klev)
      zphys_ph_tl   (inprof,1:klev+1) = yd_mwave_phys_tl (i) % ph  (1:klev+1)
      zphys_t_tl    (inprof,1:klev)   = yd_mwave_phys_tl (i) % t   (1:klev) 
      zphys_q_tl    (inprof,1:klev)   = yd_mwave_phys_tl (i) % q   (1:klev) 
      
      zphys_rfl_tl  (inprof,1:klev)   = yd_mwave_phys_tl (i) % rfl (1:klev) 
      zphys_sfl_tl  (inprof,1:klev)   = yd_mwave_phys_tl (i) % sfl (1:klev) 
      zphys_cwc_tl  (inprof,1:klev)   = yd_mwave_phys_tl (i) % cwc (1:klev) 
      zphys_cic_tl  (inprof,1:klev)   = yd_mwave_phys_tl (i) % cic (1:klev) 
      zphys_cc_tl   (inprof,1:klev)   = yd_mwave_phys_tl (i) % cc  (1:klev)
      
      zphys_t2m_tl  (inprof) = yd_mwave_phys_tl (i) % t2m
      zphys_q2m_tl  (inprof) = yd_mwave_phys_tl (i) % q2m
      zphys_u10_tl  (inprof) = yd_mwave_phys_tl (i) % u10
      zphys_v10_tl  (inprof) = yd_mwave_phys_tl (i) % v10
      zphys_tsfc_tl (inprof) = yd_mwave_phys_tl (i) % tsk 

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

      ! Adjoint & TL only : save time by not computing channels with v. high errors.
      where ( yd_mwave_rad (i,jsat) % oerr(1:inchan) < rlimit_obs_err ) &
       & lluse_channel(inprof,1:inchan) = .true.

    endif
  enddo                          

  if (inprof > 0) then
                                
    !* RTTOV-SCATT
    call mwave_obsop_rttov_tl (klev, inprof, & ! in: levels, profiles
      &  inchan                           , &  ! in: channels
      &  lluse_channel  (1:inprof,1:inchan), & ! in: which channels to do computations for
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
      &  zphys_p_tl    (1:inprof,:)       , &  ! in: pressure, TL
      &  zphys_ph_tl   (1:inprof,:)       , &  ! in: pressure half levels, TL
      &  zphys_t_tl    (1:inprof,:)       , &  ! in: temperature, TL
      &  zphys_q_tl    (1:inprof,:)       , &  ! in: spec. humidity, TL
      &  zphys_rfl_tl  (1:inprof,:)       , &  ! in: rain flux, TL 
      &  zphys_sfl_tl  (1:inprof,:)       , &  ! in: snow flux, TL
      &  zphys_cwc_tl  (1:inprof,:)       , &  ! in: cloud water content, TL 
      &  zphys_cic_tl  (1:inprof,:)       , &  ! in: cloud ice content, TL 
      &  zphys_cc_tl   (1:inprof,:)       , &  ! in: cloud coverage, TL    
      &  zphys_t2m_tl  (1:inprof)         , &  ! in: 2m-temperature, TL
      &  zphys_q2m_tl  (1:inprof)         , &  ! in: 2m-spec. humdity, TL                            
      &  zphys_u10_tl  (1:inprof)         , &  ! in: 10m-u windspeed, TL
      &  zphys_v10_tl  (1:inprof)         , &  ! in: 10m-v windspeed, TL
      &  zphys_tsfc_tl (1:inprof)         , &  ! in: skin temperature, TL      
      &  zrad_tb_fw    (1:inprof,1:inchan), &  ! out: TB's
      &  zrad_tb_tl    (1:inprof,1:inchan))    ! out: TB's, TL

    !* Restore to kproma-array                     
    do iprof = 1, inprof
      i = jprof (iprof)

      yd_mwave_rad (i,jsat) % fw (1:inchan) = zrad_tb_fw (iprof,1:inchan)
      yd_mwave_rad (i,jsat) % tl (1:inchan) = zrad_tb_tl (iprof,1:inchan)

    enddo
  endif

  if (ldmwave_test .and. inprof > 0) then
    !* Adjoint test
    call mwave_obsop_rttov_adtest (klev, inprof, &
      &  inchan                           , &  ! in: channels, max. channels
      &  lluse_channel  (1:inprof,1:inchan), & ! in: which channels to do computations for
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
      &  zphys_p_tl    (1:inprof,:)       , &  ! in: pressure, TL
      &  zphys_ph_tl   (1:inprof,:)       , &  ! in: pressure half levels, TL
      &  zphys_t_tl    (1:inprof,:)       , &  ! in: temperature, TL
      &  zphys_q_tl    (1:inprof,:)       , &  ! in: spec. humidity, TL
      &  zphys_rfl_tl  (1:inprof,:)       , &  ! in: rain flux, TL 
      &  zphys_sfl_tl  (1:inprof,:)       , &  ! in: snow flux, TL
      &  zphys_cwc_tl  (1:inprof,:)       , &  ! in: cloud water content, TL 
      &  zphys_cic_tl  (1:inprof,:)       , &  ! in: cloud ice content, TL 
      &  zphys_cc_tl   (1:inprof,:)       , &  ! in: cloud coverage, TL    
      &  zphys_t2m_tl  (1:inprof)         , &  ! in: 2m-temperature, TL
      &  zphys_q2m_tl  (1:inprof)         , &  ! in: 2m-spec. humdity, TL                            
      &  zphys_u10_tl  (1:inprof)         , &  ! in: 10m-u windspeed, TL
      &  zphys_v10_tl  (1:inprof)         , &  ! in: 10m-v windspeed, TL
      &  zphys_tsfc_tl (1:inprof) )            ! in: skin temperature, TL      
  endif

enddo

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',1,zhook_handle) 

end subroutine mwave_obsop_tl
