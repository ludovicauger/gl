subroutine mwave_obsop_tl (kstart, kend, kproma, klev, kchannels, &           ! in: dimensions        
                        &  yd_mwave_phys_fw, yd_mwave_phys_tl, yd_mwave_rad)  ! in/out: 2d/3d fields, FW/TL

!**** Tangent-linear of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call TL of RTTOV-interface of observation operator

!     MWAVE_OBSOP_TL is called from CALLPARTL (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, robs_err_cld  
     
implicit none
         
!* Common variables
integer (kind=jpim), intent    (in)    :: kstart, kend, kproma, klev, kchannels

type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kproma), yd_mwave_phys_tl (kproma)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (kproma)
  
!* OTHER                      
integer (kind=jpim) :: ifrequencies, ichannels, ibtout, iprof, inprof, iproma
integer (kind=jpim), dimension (kproma) :: jchannels, jprof

real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_fw  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_fw, zphys_sfl_fw  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_fw, zphys_cic_fw , zphys_cc_fw
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_fw  , zphys_t_fw   , zphys_q_fw 
real    (kind=jprb), dimension (kproma)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kproma)        :: zphys_lsm_fw, zphys_tsfc_fw
             
real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_tl  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_tl, zphys_sfl_tl  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_tl, zphys_cic_tl , zphys_cc_tl
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_tl  , zphys_t_tl   , zphys_q_tl  
real    (kind=jprb), dimension (kproma)        :: zphys_u10_tl, zphys_v10_tl , zphys_t2m_tl , zphys_q2m_tl
real    (kind=jprb), dimension (kproma)        :: zphys_lsm_tl, zphys_tsfc_tl
             
real    (kind=jprb), dimension (kproma,kchannels) :: zrad_tb_fw, zrad_tb_tl

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
!#include "mwave_rttov_dim.intfb.h"
!#include "mwave_obsop_rttov_tl.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',0,zhook_handle)

!* Extract active profiles
inprof    = 0
jprof (:) = 0

do iproma = kstart, kend
!* Re-check land-sea contamination (resolution dependent)
   if (yd_mwave_phys_fw (iproma) % lsm /= 0.0_JPRB) yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 4)
   
   if (yd_mwave_rad (iproma) % screen == 1) then 
      inprof = inprof + 1
      jprof (inprof) = iproma
   
      zphys_p_fw    (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % p   (1:klev)
      zphys_ph_fw   (inprof,1:klev+1) = yd_mwave_phys_fw (iproma) % ph  (1:klev+1)
      zphys_t_fw    (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % t   (1:klev) 
      zphys_q_fw    (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % q   (1:klev) 
      
      zphys_rfl_fw  (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % rfl (1:klev) 
      zphys_sfl_fw  (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % sfl (1:klev) 
      zphys_cwc_fw  (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % cwc (1:klev) 
      zphys_cic_fw  (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % cic (1:klev) 
      zphys_cc_fw   (inprof,1:klev)   = yd_mwave_phys_fw (iproma) % cc  (1:klev)
      
      zphys_t2m_fw  (inprof) = yd_mwave_phys_fw (iproma) % t2m
      zphys_q2m_fw  (inprof) = yd_mwave_phys_fw (iproma) % q2m
      zphys_u10_fw  (inprof) = yd_mwave_phys_fw (iproma) % u10
      zphys_v10_fw  (inprof) = yd_mwave_phys_fw (iproma) % v10
      zphys_lsm_fw  (inprof) = yd_mwave_phys_fw (iproma) % lsm
      zphys_tsfc_fw (inprof) = yd_mwave_phys_fw (iproma) % tsk 

      zphys_p_tl    (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % p   (1:klev)
      zphys_ph_tl   (inprof,1:klev+1) = yd_mwave_phys_tl (iproma) % ph  (1:klev+1)
      zphys_t_tl    (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % t   (1:klev) 
      zphys_q_tl    (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % q   (1:klev) 
      
      zphys_rfl_tl  (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % rfl (1:klev) 
      zphys_sfl_tl  (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % sfl (1:klev) 
      zphys_cwc_tl  (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % cwc (1:klev) 
      zphys_cic_tl  (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % cic (1:klev) 
      zphys_cc_tl   (inprof,1:klev)   = yd_mwave_phys_tl (iproma) % cc  (1:klev)
      
      zphys_t2m_tl  (inprof) = yd_mwave_phys_tl (iproma) % t2m
      zphys_q2m_tl  (inprof) = yd_mwave_phys_tl (iproma) % q2m
      zphys_u10_tl  (inprof) = yd_mwave_phys_tl (iproma) % u10
      zphys_v10_tl  (inprof) = yd_mwave_phys_tl (iproma) % v10
      zphys_lsm_tl  (inprof) = yd_mwave_phys_tl (iproma) % lsm
      zphys_tsfc_tl (inprof) = yd_mwave_phys_tl (iproma) % tsk 
  endif
enddo                          

if (inprof > 0) then

!* Initialize hydrometeors
!* RTTOV channels/profile dimensions
    jchannels (:) = kchannels

    call mwave_rttov_dim (inprof              , &  ! in:  #profiles
                        & jchannels (1:inprof), &  ! in:  max. #channels
                        & ifrequencies        , &  ! out: #profiles*#frequencies
                        & ichannels           , &  ! out: #profiles*#channels
                        & ibtout)                  ! out: #profiles*#TB's
                                
!* Initialize TB's
    zrad_tb_fw (:,:) = 0.0_JPRB
    zrad_tb_tl (:,:) = 0.0_JPRB

!* RTTOV-SCATT
    call mwave_obsop_rttov_tl (klev, inprof, &
                            &  kchannels, jchannels (1:inprof)  , &  ! in: levels, profiles, max. channels
                            &  ifrequencies, ichannels, ibtout , &  ! in: dimensions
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
                            &  zphys_lsm_fw  (1:inprof)         , &  ! in: land fraction
                            &  zphys_tsfc_fw (1:inprof)         , &  ! in: skin temperature      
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
                            &  zphys_lsm_tl  (1:inprof)         , &  ! in: land fraction, TL
                            &  zphys_tsfc_tl (1:inprof)         , &  ! in: skin temperature, TL      
                            &  zrad_tb_fw    (1:inprof,:)       , &  ! out: TB's
                            &  zrad_tb_tl    (1:inprof,:))           ! out: TB's, TL

!* Restore to kproma-array                     
    do iprof = 1, inprof
       iproma = jprof (iprof) 
      
       yd_mwave_rad (iproma) % fw   (1:kchannels) = zrad_tb_fw (iprof,1:kchannels)
       yd_mwave_rad (iproma) % tl   (1:kchannels) = zrad_tb_tl (iprof,1:kchannels)
       yd_mwave_rad (iproma) % oerr (1:kchannels) = robs_err_cld     (1:kchannels)
    enddo
endif

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',1,zhook_handle) 

end subroutine mwave_obsop_tl
