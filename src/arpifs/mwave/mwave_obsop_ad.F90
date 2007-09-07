subroutine mwave_obsop_ad (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions
                       &   kscreen_fw                           , &  ! in: screening index
                       &   pmwave_3dx_fw                        , &  ! in/out: 3d fields, FW
                       &   pmwave_2dx_fw                        , &  ! in:     2d fields, FW
                       &   pmwave_3dy_fw                        , &  ! in/out: 3d fields, FW
                       &   pmwave_3dx_ad                        , &  ! in/out: 3d fields, AD
                       &   pmwave_2dx_ad                        , &  ! in/out: 2d fields, AD
                       &   pmwave_3dy_ad                        )    ! in/out: 3d fields, AD

!**** Adjoint of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    December 2005

!     1. Call simplified moist physics
!     2. Call AD of RTTOV-interface of observation operator
!     3. Call AD of simplified moist physics

!     MWAVE_OBSOP_AD is called from CALLPARAD (ifs/phys_ec)

!     Modifications:
!

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook,   dr_hook

!* IFS
use yommwave, only: nmwave_3dx, nmwave_2dx, nmwave_3dy     
     
implicit none
         
!* Common variables
integer (kind=jpim), intent    (in)                     :: kstart, kend, kproma, klev, kchannels
integer (kind=jpim), intent    (inout), dimension (kproma) :: kscreen_fw

real    (kind=jprb), intent    (inout), dimension (nmwave_3dx,kproma,klev+1)    :: pmwave_3dx_fw, pmwave_3dx_ad
real    (kind=jprb), intent    (inout), dimension (nmwave_2dx,kproma)           :: pmwave_2dx_fw, pmwave_2dx_ad
real    (kind=jprb), intent    (inout), dimension (nmwave_3dy,kproma,kchannels) :: pmwave_3dy_fw, pmwave_3dy_ad
  
!* OTHER                      
integer (kind=jpim) :: iprint, ifrequencies, ichannels, ibtout, iprof, inprof, iproma
integer (kind=jpim), dimension (kproma) :: jchannels, jprof

real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_fw  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_fw, zphys_sfl_fw  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_fw, zphys_cic_fw , zphys_cc_fw
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_fw  , zphys_t_fw   , zphys_q_fw   , zphys_tet_fw , zphys_teq_fw
real    (kind=jprb), dimension (kproma)        :: zphys_sh_fw , zphys_lh_fw  , zphys_us_fw  , zphys_vs_fw
real    (kind=jprb), dimension (kproma)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kproma)        :: zphys_lsm_fw, zphys_psfc_fw, zphys_tsfc_fw
real    (kind=jprb), dimension (kproma)        :: zphys_crf_fw, zphys_srf_fw
             
real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_ad  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_ad , zphys_sfl_ad  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_ad , zphys_cic_ad , zphys_cc_ad
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_ad   , zphys_t_ad   , zphys_q_ad   , zphys_tet_ad , zphys_teq_ad
real    (kind=jprb), dimension (kproma)        :: zphys_sh_ad  , zphys_lh_ad  , zphys_us_ad  , zphys_vs_ad
real    (kind=jprb), dimension (kproma)        :: zphys_u10_ad , zphys_v10_ad , zphys_t2m_ad , zphys_q2m_ad
real    (kind=jprb), dimension (kproma)        :: zphys_psfc_ad, zphys_tsfc_ad
real    (kind=jprb), dimension (kproma)        :: zphys_crf_ad , zphys_srf_ad
             
real    (kind=jprb), dimension (kproma,kchannels) :: zrad_tb_fw, zrad_tb_ad

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "phys_nl.intfb.h"
#include "phys_ad.intfb.h"
!#include "mwave_rttov_dim.intfb.h"
!#include "mwave_obsop_rttov_ad.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_AD',0,zhook_handle)

iprint = 0  
  
!* Extract active profiles
inprof     = 0
jprof (:) = 0

where(pmwave_2dx_fw(10,kstart:kend) /= 0.0_JPRB)kscreen_fw(kstart:kend)=ibset (kscreen_fw (kstart:kend), 4)

do iproma = kstart, kend
   if (kscreen_fw (iproma) == 1) then 
      inprof = inprof + 1
      jprof (inprof) = iproma
   
      zphys_p_fw    (inprof,1:klev)   = pmwave_3dx_fw ( 1,iproma,1:klev)
      zphys_ph_fw   (inprof,1:klev+1) = pmwave_3dx_fw ( 2,iproma,1:klev+1)
      zphys_t_fw    (inprof,1:klev)   = pmwave_3dx_fw ( 3,iproma,1:klev)
      zphys_q_fw    (inprof,1:klev)   = pmwave_3dx_fw ( 4,iproma,1:klev)
      zphys_tet_fw  (inprof,1:klev)   = pmwave_3dx_fw ( 5,iproma,1:klev)
      zphys_teq_fw  (inprof,1:klev)   = pmwave_3dx_fw ( 6,iproma,1:klev)

      zphys_psfc_fw (inprof) = pmwave_3dx_fw ( 2,iproma,klev+1)
      zphys_sh_fw   (inprof) = pmwave_2dx_fw ( 1,iproma)
      zphys_lh_fw   (inprof) = pmwave_2dx_fw ( 2,iproma)
      zphys_us_fw   (inprof) = pmwave_2dx_fw ( 3,iproma)
      zphys_vs_fw   (inprof) = pmwave_2dx_fw ( 4,iproma)
      zphys_u10_fw  (inprof) = pmwave_2dx_fw ( 5,iproma)              
      zphys_v10_fw  (inprof) = pmwave_2dx_fw ( 6,iproma)                
      zphys_t2m_fw  (inprof) = pmwave_2dx_fw ( 7,iproma)              
      zphys_q2m_fw  (inprof) = pmwave_2dx_fw ( 8,iproma)                                
      zphys_tsfc_fw (inprof) = pmwave_2dx_fw ( 9,iproma)
      zphys_lsm_fw  (inprof) = pmwave_2dx_fw (10,iproma)   
  endif
enddo                          

if (inprof > 0) then

!* Initialize hydrometeors
    zphys_rfl_fw (:,:) = 0.0_JPRB
    zphys_sfl_fw (:,:) = 0.0_JPRB
    zphys_cwc_fw (:,:) = 0.0_JPRB
    zphys_cic_fw (:,:) = 0.0_JPRB
    zphys_cc_fw  (:,:) = 0.0_JPRB
    zphys_srf_fw (:)   = 0.0_JPRB
    zphys_crf_fw (:)   = 0.0_JPRB

!* Moist physics
    call phys_nl (iprint, klev, inprof    , &
              &   zphys_t_fw    (1:inprof,:), &  ! in:  temperature 
              &   zphys_q_fw    (1:inprof,:), &  ! in:  spec. humidity
              &   zphys_p_fw    (1:inprof,:), &  ! in:  pressure
              &   zphys_ph_fw   (1:inprof,:), &  ! in:  pressure half levels 
              &   zphys_tet_fw  (1:inprof,:), &  ! in:  temperature tendencies
              &   zphys_teq_fw  (1:inprof,:), &  ! in:  spec. humidity tendencies
              &   zphys_psfc_fw (1:inprof)  , &  ! in:  surface pressure  
              &   zphys_sh_fw   (1:inprof)  , &  ! in:  sensible heat flux 
              &   zphys_lh_fw   (1:inprof)  , &  ! in:  latent heat flux
              &   zphys_us_fw   (1:inprof)  , &  ! in:  u-wind stress 
              &   zphys_vs_fw   (1:inprof)  , &  ! in:  v-wind stress
              &   zphys_rfl_fw  (1:inprof,:), &  ! out: rain flux
              &   zphys_sfl_fw  (1:inprof,:), &  ! out: snow flux
              &   zphys_cwc_fw  (1:inprof,:), &  ! out: cloud water content
              &   zphys_cic_fw  (1:inprof,:), &  ! out: cloud ice content
              &   zphys_cc_fw   (1:inprof,:), &  ! out: cloud coverage
              &   zphys_srf_fw  (1:inprof)  , &  ! out: strt. rain flux at sfc
              &   zphys_crf_fw  (1:inprof))      ! out: conv. rain flux at sfc
          
!* RTTOV channels/profile dimensions
    jchannels (:) = kchannels

    call mwave_rttov_dim (inprof              , &  ! in:  #profiles
                        & jchannels (1:inprof), &  ! in:  max. #channels
                        & ifrequencies       , &  ! out: #profiles*#frequencies
                        & ichannels          , &  ! out: #profiles*#channels
                        & ibtout)                 ! out: #profiles*#TB's
                                
!* Set input perturbations
    do iprof = 1, inprof
       zrad_tb_ad (iprof,1:kchannels) = pmwave_3dy_ad (4,jprof (iprof),1:kchannels)
       pmwave_3dy_ad (4,jprof (iprof),1:kchannels) = 0.0_JPRB
       
       zphys_tet_ad (iprof,1:klev) = pmwave_3dx_ad (5,jprof (iprof),1:klev)
       zphys_teq_ad (iprof,1:klev) = pmwave_3dx_ad (6,jprof (iprof),1:klev)
       pmwave_3dx_ad (5:6,jprof (iprof),1:klev) = 0.0_JPRB
       
       zphys_srf_ad (iprof) = pmwave_2dx_ad (13,jprof (iprof))
       zphys_crf_ad (iprof) = pmwave_2dx_ad (14,jprof (iprof))
       pmwave_2dx_ad (13:14,jprof (iprof)) = 0.0_JPRB
    enddo

!* RTTOV-SCATT
    zphys_rfl_ad  (:,:) = 0.0_JPRB 
    zphys_sfl_ad  (:,:) = 0.0_JPRB 
    zphys_cwc_ad  (:,:) = 0.0_JPRB 
    zphys_cic_ad  (:,:) = 0.0_JPRB 
    zphys_cc_ad   (:,:) = 0.0_JPRB 
       
    zphys_p_ad    (:,:) = 0.0_JPRB 
    zphys_ph_ad   (:,:) = 0.0_JPRB
    zphys_t_ad    (:,:) = 0.0_JPRB
    zphys_q_ad    (:,:) = 0.0_JPRB
    
    zphys_t2m_ad  (:)   = 0.0_JPRB
    zphys_q2m_ad  (:)   = 0.0_JPRB
    zphys_u10_ad  (:)   = 0.0_JPRB
    zphys_v10_ad  (:)   = 0.0_JPRB
    zphys_psfc_ad (:)   = 0.0_JPRB
    zphys_tsfc_ad (:)   = 0.0_JPRB
    
    call mwave_obsop_rttov_ad (klev, inprof, &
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
                            &  zphys_psfc_fw (1:inprof)         , &  ! in: surface pressure
                            &  zphys_tsfc_fw (1:inprof)         , &  ! in: skin temperature      
                            &  zphys_p_ad    (1:inprof,:)       , &  ! inout: pressure, AD
                            &  zphys_ph_ad   (1:inprof,:)       , &  ! inout: pressure half levels, AD
                            &  zphys_t_ad    (1:inprof,:)       , &  ! inout: temperature, AD
                            &  zphys_q_ad    (1:inprof,:)       , &  ! inout: spec. humidity, AD
                            &  zphys_rfl_ad  (1:inprof,:)       , &  ! inout: rain flux, AD 
                            &  zphys_sfl_ad  (1:inprof,:)       , &  ! inout: snow flux, AD
                            &  zphys_cwc_ad  (1:inprof,:)       , &  ! inout: cloud water content, AD 
                            &  zphys_cic_ad  (1:inprof,:)       , &  ! inout: cloud ice content, AD 
                            &  zphys_cc_ad   (1:inprof,:)       , &  ! inout: cloud coverage, AD    
                            &  zphys_t2m_ad  (1:inprof)         , &  ! inout: 2m-temperature, AD
                            &  zphys_q2m_ad  (1:inprof)         , &  ! inout: 2m-spec. humdity, AD                            
                            &  zphys_u10_ad  (1:inprof)         , &  ! inout: 10m-u windspeed, AD
                            &  zphys_v10_ad  (1:inprof)         , &  ! inout: 10m-v windspeed, AD
                            &  zphys_psfc_ad (1:inprof)         , &  ! inout: surface pressure, AD
                            &  zphys_tsfc_ad (1:inprof)         , &  ! inout: skin temperature, AD      
                            &  zrad_tb_fw    (1:inprof,:)       , &  ! out: TB's
                            &  zrad_tb_ad    (1:inprof,:))           ! in:  TB's, AD

!* Initialize moist physics output, AD, not used by RT
    zphys_lh_ad   (:)  = 0.0_JPRB
    zphys_sh_ad   (:)  = 0.0_JPRB
    zphys_us_ad   (:)  = 0.0_JPRB
    zphys_vs_ad   (:)  = 0.0_JPRB    

!* Initialize hydrometeors
    zphys_rfl_fw (:,:) = 0.0_JPRB
    zphys_sfl_fw (:,:) = 0.0_JPRB
    zphys_cwc_fw (:,:) = 0.0_JPRB
    zphys_cic_fw (:,:) = 0.0_JPRB
    zphys_cc_fw  (:,:) = 0.0_JPRB
    
    zphys_srf_fw (:)   = 0.0_JPRB
    zphys_crf_fw (:)   = 0.0_JPRB

!* Reset forward tendency fields
    do iprof = 1, inprof
       zphys_p_fw    (iprof,1:klev)   = pmwave_3dx_fw ( 1,jprof (iprof),1:klev)
       zphys_ph_fw   (iprof,1:klev+1) = pmwave_3dx_fw ( 2,jprof (iprof),1:klev+1)
       zphys_t_fw    (iprof,1:klev)   = pmwave_3dx_fw ( 3,jprof (iprof),1:klev)
       zphys_q_fw    (iprof,1:klev)   = pmwave_3dx_fw ( 4,jprof (iprof),1:klev)
       zphys_tet_fw  (iprof,1:klev)   = pmwave_3dx_fw ( 5,jprof (iprof),1:klev)
       zphys_teq_fw  (iprof,1:klev)   = pmwave_3dx_fw ( 6,jprof (iprof),1:klev)

       zphys_psfc_fw (iprof) = pmwave_3dx_fw ( 2,jprof (iprof),klev+1)
       zphys_sh_fw   (iprof) = pmwave_2dx_fw ( 1,jprof (iprof))
       zphys_lh_fw   (iprof) = pmwave_2dx_fw ( 2,jprof (iprof))
       zphys_us_fw   (iprof) = pmwave_2dx_fw ( 3,jprof (iprof))
       zphys_vs_fw   (iprof) = pmwave_2dx_fw ( 4,jprof (iprof))
       zphys_u10_fw  (iprof) = pmwave_2dx_fw ( 5,jprof (iprof))              
       zphys_v10_fw  (iprof) = pmwave_2dx_fw ( 6,jprof (iprof))                
       zphys_t2m_fw  (iprof) = pmwave_2dx_fw ( 7,jprof (iprof))              
       zphys_q2m_fw  (iprof) = pmwave_2dx_fw ( 8,jprof (iprof))                                
       zphys_tsfc_fw (iprof) = pmwave_2dx_fw ( 9,jprof (iprof))
       zphys_lsm_fw  (iprof) = pmwave_2dx_fw (10,jprof (iprof))   
    enddo                          

    call phys_ad (iprint, klev, inprof    , &
              &   zphys_t_fw    (1:inprof,:), &  ! in:  temperature 
              &   zphys_q_fw    (1:inprof,:), &  ! in:  spec. humidity
              &   zphys_p_fw    (1:inprof,:), &  ! in:  pressure
              &   zphys_ph_fw   (1:inprof,:), &  ! in:  pressure half levels 
              &   zphys_tet_fw  (1:inprof,:), &  ! in:  temperature tendencies
              &   zphys_teq_fw  (1:inprof,:), &  ! in:  spec. humidity tendencies
              &   zphys_psfc_fw (1:inprof)  , &  ! in:  surface pressure  
              &   zphys_sh_fw   (1:inprof)  , &  ! in:  sensible heat flux 
              &   zphys_lh_fw   (1:inprof)  , &  ! in:  latent heat flux
              &   zphys_us_fw   (1:inprof)  , &  ! in:  u-wind stress 
              &   zphys_vs_fw   (1:inprof)  , &  ! in:  v-wind stress
              &   zphys_rfl_fw  (1:inprof,:), &  ! out: rain flux
              &   zphys_sfl_fw  (1:inprof,:), &  ! out: snow flux
              &   zphys_cwc_fw  (1:inprof,:), &  ! out: cloud water content
              &   zphys_cic_fw  (1:inprof,:), &  ! out: cloud ice content
              &   zphys_cc_fw   (1:inprof,:), &  ! out: cloud coverage
              &   zphys_srf_fw  (1:inprof)  , &  ! out: strt. rain flux at sfc
              &   zphys_crf_fw  (1:inprof)  , &  ! out: conv. rain flux at sfc
              &   zphys_t_ad    (1:inprof,:), &  ! inout: temperature, AD 
              &   zphys_q_ad    (1:inprof,:), &  ! inout: spec. humidity, AD
              &   zphys_p_ad    (1:inprof,:), &  ! inout: pressure, AD
              &   zphys_ph_ad   (1:inprof,:), &  ! inout: pressure half levels, AD 
              &   zphys_tet_ad  (1:inprof,:), &  ! inout: temperature tendencies, AD
              &   zphys_teq_ad  (1:inprof,:), &  ! inout: spec. humidity tendencies, AD
              &   zphys_psfc_ad (1:inprof)  , &  ! inout: surface pressure, AD  
              &   zphys_sh_ad   (1:inprof)  , &  ! inout: sensible heat flux, AD 
              &   zphys_lh_ad   (1:inprof)  , &  ! inout: latent heat flux, AD
              &   zphys_us_ad   (1:inprof)  , &  ! inout: u-wind stress, AD 
              &   zphys_vs_ad   (1:inprof)  , &  ! inout: v-wind stress, AD
              &   zphys_rfl_ad  (1:inprof,:), &  ! inout: rain flux, AD
              &   zphys_sfl_ad  (1:inprof,:), &  ! inout: snow flux, AD
              &   zphys_cwc_ad  (1:inprof,:), &  ! inout: cloud water content, AD
              &   zphys_cic_ad  (1:inprof,:), &  ! inout: cloud ice content, AD
              &   zphys_cc_ad   (1:inprof,:), &  ! inout: cloud coverage, AD
              &   zphys_srf_ad  (1:inprof)  , &  ! inout: strt. rain flux at sfc, AD
              &   zphys_crf_ad  (1:inprof))      ! inout: conv. rain flux at sfc, AD
          
!* Restore to kproma-array                     
    do iprof = 1, inprof
       pmwave_3dy_fw ( 4,jprof (iprof),1:kchannels) = zrad_tb_fw (iprof,1:kchannels)

       pmwave_3dx_ad ( 2,jprof (iprof),klev+1) = pmwave_3dx_ad ( 2,jprof (iprof),klev+1) + zphys_psfc_ad (iprof)
       zphys_psfc_ad (iprof) = 0.0_JPRB 
       
       pmwave_2dx_ad ( 1,jprof (iprof)) = pmwave_2dx_ad ( 1,jprof (iprof)) + zphys_sh_ad   (iprof)
       pmwave_2dx_ad ( 2,jprof (iprof)) = pmwave_2dx_ad ( 2,jprof (iprof)) + zphys_lh_ad   (iprof)
       pmwave_2dx_ad ( 3,jprof (iprof)) = pmwave_2dx_ad ( 3,jprof (iprof)) + zphys_us_ad   (iprof)
       pmwave_2dx_ad ( 4,jprof (iprof)) = pmwave_2dx_ad ( 4,jprof (iprof)) + zphys_vs_ad   (iprof)
       pmwave_2dx_ad ( 5,jprof (iprof)) = pmwave_2dx_ad ( 5,jprof (iprof)) + zphys_u10_ad  (iprof)           
       pmwave_2dx_ad ( 6,jprof (iprof)) = pmwave_2dx_ad ( 6,jprof (iprof)) + zphys_v10_ad  (iprof)                
       pmwave_2dx_ad ( 7,jprof (iprof)) = pmwave_2dx_ad ( 7,jprof (iprof)) + zphys_t2m_ad  (iprof)             
       pmwave_2dx_ad ( 8,jprof (iprof)) = pmwave_2dx_ad ( 8,jprof (iprof)) + zphys_q2m_ad  (iprof)                               
       pmwave_2dx_ad ( 9,jprof (iprof)) = pmwave_2dx_ad ( 9,jprof (iprof)) + zphys_tsfc_ad (iprof) 
       
       zphys_sh_ad   (iprof) = 0.0_JPRB
       zphys_lh_ad   (iprof) = 0.0_JPRB
       zphys_us_ad   (iprof) = 0.0_JPRB
       zphys_vs_ad   (iprof) = 0.0_JPRB
       zphys_u10_ad  (iprof) = 0.0_JPRB           
       zphys_v10_ad  (iprof) = 0.0_JPRB                
       zphys_t2m_ad  (iprof) = 0.0_JPRB             
       zphys_q2m_ad  (iprof) = 0.0_JPRB                               
       zphys_tsfc_ad (iprof) = 0.0_JPRB 

       pmwave_3dx_ad ( 1,jprof (iprof),1:klev)   = pmwave_3dx_ad ( 1,jprof (iprof),1:klev)   + zphys_p_ad   (iprof,1:klev)
       pmwave_3dx_ad ( 2,jprof (iprof),1:klev+1) = pmwave_3dx_ad ( 2,jprof (iprof),1:klev+1) + zphys_ph_ad  (iprof,1:klev+1)
       pmwave_3dx_ad ( 3,jprof (iprof),1:klev)   = pmwave_3dx_ad ( 3,jprof (iprof),1:klev)   + zphys_t_ad   (iprof,1:klev)
       pmwave_3dx_ad ( 4,jprof (iprof),1:klev)   = pmwave_3dx_ad ( 4,jprof (iprof),1:klev)   + zphys_q_ad   (iprof,1:klev)
       pmwave_3dx_ad ( 5,jprof (iprof),1:klev)   = pmwave_3dx_ad ( 5,jprof (iprof),1:klev)   + zphys_tet_ad (iprof,1:klev)
       pmwave_3dx_ad ( 6,jprof (iprof),1:klev)   = pmwave_3dx_ad ( 6,jprof (iprof),1:klev)   + zphys_teq_ad (iprof,1:klev)
                
       zphys_p_ad   (iprof,1:klev)   = 0.0_JPRB
       zphys_ph_ad  (iprof,1:klev+1) = 0.0_JPRB
       zphys_t_ad   (iprof,1:klev)   = 0.0_JPRB
       zphys_q_ad   (iprof,1:klev)   = 0.0_JPRB
       zphys_tet_ad (iprof,1:klev)   = 0.0_JPRB
       zphys_teq_ad (iprof,1:klev)   = 0.0_JPRB
    enddo
endif

if (lhook) call dr_hook ('MWAVE_OBSOP_AD',1,zhook_handle) 

end subroutine mwave_obsop_ad
