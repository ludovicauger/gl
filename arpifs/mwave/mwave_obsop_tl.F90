subroutine mwave_obsop_tl (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions        
                       &   kscreen_fw                           , &  ! in: screening index
                       &   pmwave_3dx_fw                        , &  ! in/out: 3d fields, FW
                       &   pmwave_2dx_fw                        , &  ! in:     2d fields, FW
                       &   pmwave_3dy_fw                        , &  ! in/out: 3d fields, FW
                       &   pmwave_3dx_tl                        , &  ! in/out: 3d fields, TL
                       &   pmwave_2dx_tl                        , &  ! in:     2d fields, TL
                       &   pmwave_3dy_tl                        )    ! in/out: 3d fields, TL

!**** Tangent-linear of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call TL of simplified moist physics
!     2. Call TL of RTTOV-interface of observation operator

!     MWAVE_OBSOP_TL is called from CALLPARTL (ifs/phys_ec)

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

real    (kind=jprb), intent    (inout), dimension (nmwave_3dx,kproma,klev+1)    :: pmwave_3dx_fw, pmwave_3dx_tl
real    (kind=jprb), intent    (inout), dimension (nmwave_2dx,kproma)           :: pmwave_2dx_fw, pmwave_2dx_tl
real    (kind=jprb), intent    (inout), dimension (nmwave_3dy,kproma,kchannels) :: pmwave_3dy_fw, pmwave_3dy_tl
  
!* OTHER                      
integer (kind=jpim) :: iprint, ifrequencies, ichannels, ibtout, iprof, inprof, iproma
integer (kind=jpim), dimension (kproma) :: jchannels, jprof

real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_fw  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_fw , zphys_sfl_fw  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_fw , zphys_cic_fw, zphys_cc_fw
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_fw   , zphys_t_fw  , zphys_q_fw   , zphys_tet_fw , zphys_teq_fw
real    (kind=jprb), dimension (kproma)        :: zphys_sh_fw  , zphys_lh_fw , zphys_us_fw  , zphys_vs_fw
real    (kind=jprb), dimension (kproma)        :: zphys_u10_fw , zphys_v10_fw, zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kproma)        :: zphys_lsm_fw, zphys_psfc_fw, zphys_tsfc_fw
real    (kind=jprb), dimension (kproma)        :: zphys_crf_fw , zphys_srf_fw
             
real    (kind=jprb), dimension (kproma,klev+1) :: zphys_ph_tl  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_rfl_tl , zphys_sfl_tl  
real    (kind=jprb), dimension (kproma,klev)   :: zphys_cwc_tl , zphys_cic_tl , zphys_cc_tl
real    (kind=jprb), dimension (kproma,klev)   :: zphys_p_tl   , zphys_t_tl   , zphys_q_tl   , zphys_tet_tl , zphys_teq_tl
real    (kind=jprb), dimension (kproma)        :: zphys_sh_tl  , zphys_lh_tl  , zphys_us_tl  , zphys_vs_tl
real    (kind=jprb), dimension (kproma)        :: zphys_u10_tl , zphys_v10_tl , zphys_t2m_tl , zphys_q2m_tl
real    (kind=jprb), dimension (kproma)        :: zphys_psfc_tl, zphys_tsfc_tl
real    (kind=jprb), dimension (kproma)        :: zphys_crf_tl , zphys_srf_tl
             
real    (kind=jprb), dimension (kproma,kchannels) :: zrad_tb_fw, zrad_tb_tl

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "phys_tl.intfb.h"
!#include "mwave_rttov_dim.intfb.h"
!#include "mwave_obsop_rttov_tl.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',0,zhook_handle)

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
                  
      zphys_p_tl    (inprof,1:klev)   = pmwave_3dx_tl ( 1,iproma,1:klev)
      zphys_ph_tl   (inprof,1:klev+1) = pmwave_3dx_tl ( 2,iproma,1:klev+1)
      zphys_t_tl    (inprof,1:klev)   = pmwave_3dx_tl ( 3,iproma,1:klev)
      zphys_q_tl    (inprof,1:klev)   = pmwave_3dx_tl ( 4,iproma,1:klev)
      zphys_tet_tl  (inprof,1:klev)   = pmwave_3dx_tl ( 5,iproma,1:klev)
      zphys_teq_tl  (inprof,1:klev)   = pmwave_3dx_tl ( 6,iproma,1:klev)

      zphys_psfc_tl (inprof) = pmwave_3dx_tl ( 2,iproma,klev+1)
      zphys_sh_tl   (inprof) = pmwave_2dx_tl ( 1,iproma)
      zphys_lh_tl   (inprof) = pmwave_2dx_tl ( 2,iproma)
      zphys_us_tl   (inprof) = pmwave_2dx_tl ( 3,iproma)
      zphys_vs_tl   (inprof) = pmwave_2dx_tl ( 4,iproma)
      zphys_u10_tl  (inprof) = pmwave_2dx_tl ( 5,iproma)              
      zphys_v10_tl  (inprof) = pmwave_2dx_tl ( 6,iproma)                
      zphys_t2m_tl  (inprof) = pmwave_2dx_tl ( 7,iproma)              
      zphys_q2m_tl  (inprof) = pmwave_2dx_tl ( 8,iproma)                                
      zphys_tsfc_tl (inprof) = pmwave_2dx_tl ( 9,iproma)                  
  endif
enddo                          

if (inprof > 0) then

!* Initialize hydrometeors
    zphys_rfl_fw (:,:) = 0.0_JPRB
    zphys_sfl_fw (:,:) = 0.0_JPRB
    zphys_cwc_fw (:,:) = 0.0_JPRB
    zphys_cic_fw (:,:) = 0.0_JPRB
    zphys_cc_fw  (:,:) = 0.0_JPRB
    zphys_crf_fw (:)   = 0.0_JPRB
    zphys_srf_fw (:)   = 0.0_JPRB

    zphys_rfl_tl (:,:) = 0.0_JPRB
    zphys_sfl_tl (:,:) = 0.0_JPRB
    zphys_cwc_tl (:,:) = 0.0_JPRB
    zphys_cic_tl (:,:) = 0.0_JPRB
    zphys_cc_tl  (:,:) = 0.0_JPRB
    zphys_crf_tl (:)   = 0.0_JPRB
    zphys_srf_tl (:)   = 0.0_JPRB

!* Moist physics
    call phys_tl (iprint, klev, inprof    , &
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
              &   zphys_rfl_fw  (1:inprof,:), &  ! inout: rain flux
              &   zphys_sfl_fw  (1:inprof,:), &  ! inout: snow flux
              &   zphys_cwc_fw  (1:inprof,:), &  ! inout: cloud water content
              &   zphys_cic_fw  (1:inprof,:), &  ! inout: cloud ice content
              &   zphys_cc_fw   (1:inprof,:), &  ! inout: cloud coverage
              &   zphys_srf_fw  (1:inprof)  , &  ! inout: strt. rain flux at sfc
              &   zphys_crf_fw  (1:inprof)  , &  ! inout: conv. rain flux at sfc
              &   zphys_t_tl    (1:inprof,:), &  ! in:  temperature, TL 
              &   zphys_q_tl    (1:inprof,:), &  ! in:  spec. humidity, TL
              &   zphys_p_tl    (1:inprof,:), &  ! in:  pressure, TL
              &   zphys_ph_tl   (1:inprof,:), &  ! in:  pressure half levels, TL 
              &   zphys_tet_tl  (1:inprof,:), &  ! in:  temperature tendencies, TL
              &   zphys_teq_tl  (1:inprof,:), &  ! in:  spec. humidity tendencies, TL
              &   zphys_psfc_tl (1:inprof)  , &  ! in:  surface pressure, TL  
              &   zphys_sh_tl   (1:inprof)  , &  ! in:  sensible heat flux, TL 
              &   zphys_lh_tl   (1:inprof)  , &  ! in:  latent heat flux, TL
              &   zphys_us_tl   (1:inprof)  , &  ! in:  u-wind stress, TL 
              &   zphys_vs_tl   (1:inprof)  , &  ! in:  v-wind stress, TL
              &   zphys_rfl_tl  (1:inprof,:), &  ! out: rain flux, TL
              &   zphys_sfl_tl  (1:inprof,:), &  ! out: snow flux, TL
              &   zphys_cwc_tl  (1:inprof,:), &  ! out: cloud water content, TL
              &   zphys_cic_tl  (1:inprof,:), &  ! out: cloud ice content, TL
              &   zphys_cc_tl   (1:inprof,:), &  ! out: cloud coverage, TL
              &   zphys_srf_tl  (1:inprof)  , &  ! out: strt. rain flux at sfc, TL
              &   zphys_crf_tl  (1:inprof))      ! out: conv. rain flux at sfc, TL
          
!* RTTOV channels/profile dimensions
    jchannels (:) = kchannels

    call mwave_rttov_dim (inprof              , &  ! in:  #profiles
                        & jchannels (1:inprof), &  ! in:  max. #channels
                        & ifrequencies       , &  ! out: #profiles*#frequencies
                        & ichannels          , &  ! out: #profiles*#channels
                        & ibtout)                 ! out: #profiles*#TB's
                                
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
                            &  zphys_psfc_fw (1:inprof)         , &  ! in: surface pressure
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
                            &  zphys_psfc_tl (1:inprof)         , &  ! in: surface pressure, TL
                            &  zphys_tsfc_tl (1:inprof)         , &  ! in: skin temperature, TL      
                            &  zrad_tb_fw    (1:inprof,:)       , &  ! out: TB's
                            &  zrad_tb_tl    (1:inprof,:))           ! out: TB's, TL

!* Restore to kproma-array                     
    do iprof = 1, inprof
       pmwave_3dy_fw ( 4,jprof (iprof),1:kchannels) = zrad_tb_fw (iprof,1:kchannels)
          
       pmwave_2dx_fw (13,jprof (iprof)) = zphys_srf_fw (iprof)
       pmwave_2dx_fw (14,jprof (iprof)) = zphys_crf_fw (iprof)
         
       pmwave_3dx_fw ( 5,jprof (iprof),1:klev) = zphys_tet_fw (iprof,1:klev)
       pmwave_3dx_fw ( 6,jprof (iprof),1:klev) = zphys_teq_fw (iprof,1:klev)
         
       pmwave_3dx_fw ( 7,jprof (iprof),1:klev) = zphys_rfl_fw (iprof,1:klev)
       pmwave_3dx_fw ( 8,jprof (iprof),1:klev) = zphys_sfl_fw (iprof,1:klev)
       pmwave_3dx_fw ( 9,jprof (iprof),1:klev) = zphys_cwc_fw (iprof,1:klev)
       pmwave_3dx_fw (10,jprof (iprof),1:klev) = zphys_cic_fw (iprof,1:klev)
       pmwave_3dx_fw (11,jprof (iprof),1:klev) = zphys_cc_fw  (iprof,1:klev)

       pmwave_3dy_tl ( 4,jprof (iprof),1:kchannels) = zrad_tb_tl (iprof,1:kchannels)
          
       pmwave_2dx_tl (13,jprof (iprof)) = zphys_srf_tl (iprof)
       pmwave_2dx_tl (14,jprof (iprof)) = zphys_crf_tl (iprof)
         
       pmwave_3dx_tl ( 5,jprof (iprof),1:klev) = zphys_tet_tl (iprof,1:klev)
       pmwave_3dx_tl ( 6,jprof (iprof),1:klev) = zphys_teq_tl (iprof,1:klev)
         
       pmwave_3dx_tl ( 7,jprof (iprof),1:klev) = zphys_rfl_tl (iprof,1:klev)
       pmwave_3dx_tl ( 8,jprof (iprof),1:klev) = zphys_sfl_tl (iprof,1:klev)
       pmwave_3dx_tl ( 9,jprof (iprof),1:klev) = zphys_cwc_tl (iprof,1:klev)
       pmwave_3dx_tl (10,jprof (iprof),1:klev) = zphys_cic_tl (iprof,1:klev)
       pmwave_3dx_tl (11,jprof (iprof),1:klev) = zphys_cc_tl  (iprof,1:klev)
    enddo
endif

if (lhook) call dr_hook ('MWAVE_OBSOP_TL',1,zhook_handle) 

end subroutine mwave_obsop_tl
