!
Subroutine mwave_obsop_rttov_adtest (kflevg, kproma, kchannels, & ! in: levels, profiles, max/ #channels        
      &  luse_channel, &  ! in: which channels to do computations for
      &  lrevised_azimuth, & ! in: M. Kazumori revised rwd for FASTEM-5
      &  ksat,         &  ! in: satellite index
      &  phys_p_fw   , &  ! in: pressure
      &  phys_ph_fw  , &  ! in: pressure half levels
      &  phys_t_fw   , &  ! in: temperature
      &  phys_q_fw   , &  ! in: spec. humidity
      &  phys_rain_fw, &  ! in: rain mmr (large scale) 
      &  phys_snow_fw, &  ! in: snow mmr
      &  phys_crain_fw,&  ! in: rain mmr (convective) 
      &  phys_csnow_fw,&  ! in: snow mmr
      &  phys_cwc_fw , &  ! in: cloud water content 
      &  phys_cic_fw , &  ! in: cloud ice content 
      &  phys_cc_fw  , &  ! in: cloud coverage    
      &  phys_t2m_fw , &  ! in: 2m-temperature
      &  phys_q2m_fw , &  ! in: 2m-spec. humdity                            
      &  phys_u10_fw , &  ! in: 10m-u windspeed
      &  phys_v10_fw , &  ! in: 10m-v windspeed
      &  phys_tsfc_fw, &  ! in: skin temperature
      &  pcfrac_fw   , &  ! in: cloud fraction 
      &  phys_lsm    , &  ! in: land fraction
      &  phys_lat    , &  ! in: latitude (degrees)
      &  phys_elevation, & ! in: elevation (metres)     
      &  prad_zen,     &   ! in: satellite zenith angle
      &  prad_azi,     &  ! in: satellite azimuth angle
      &  phys_p_tl   , &  ! in: pressure, TL
      &  phys_ph_tl  , &  ! in: pressure half levels, TL
      &  phys_t_tl   , &  ! in: temperature, TL
      &  phys_q_tl   , &  ! in: spec. humidity, TL
      &  phys_rain_tl, &  ! in: rain mmr (large scale) 
      &  phys_snow_tl, &  ! in: snow mmr
      &  phys_crain_tl,&  ! in: rain mmr (convective) 
      &  phys_csnow_tl,&  ! in: snow mmr
      &  phys_cwc_tl , &  ! in: cloud water content, TL 
      &  phys_cic_tl , &  ! in: cloud ice content, TL 
      &  phys_cc_tl  , &  ! in: cloud coverage, TL    
      &  phys_t2m_tl , &  ! in: 2m-temperature, TL
      &  phys_q2m_tl , &  ! in: 2m-spec. humdity, TL                            
      &  phys_u10_tl , &  ! in: 10m-u windspeed, TL
      &  phys_v10_tl , &  ! in: 10m-v windspeed, TL
      &  phys_tsfc_tl, &  ! in: skin temperature, TL
      &  pcfrac_tl   , &  ! in: cloud fraction TL  
      &  prad_ee_fw )   

!**** Adjoint test of observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    March 2006

!     1. Set TL input perturbations as supplied from MWAVE_OBSOP_TL
!     2. Call RTTOV-SCATT-TL
!     3. Set AD input perturbations
!     4. Call RTTOV-SCATT-AD
!     5. Compare scalar products
 
!     MWAVE_OBSOP_RTTOV_ADTEST can be called from MWAVE_OBSOP_TL (ifs/mwave)

!     Modifications:
!
!     21-Nov-2007   Alan Geer   RTTOV9 compatible
!     25-Apr-2008   Alan Geer   Extension to multiple sensors
!     01-Oct-2008   Alan Geer   Final working version
!     07-Apr-2010   Alan Geer   Cloud / precip fraction consistent with physics 
!     08-Mar-2011   Niels Bormann RTTOV-10
!     13-Jan-2015   Alan Geer   Possibility of multiple zenith angles (Windsat, GMI)

!**** MODULES
!* KIND     
    use parkind1   , only: jpim, jprb, jplm
!INTF_OFF
    use yomhook    , only: lhook,   dr_hook

!* IFS
    use mwave_const, only: coef_rttov
    
    use rttov_types, only: rttov_coef          
 
    use yomlun     , only: nulout, nulerr      
!INTF_ON
    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: kflevg, kproma, kchannels
    logical            , intent    (in) :: luse_channel(kproma,kchannels)
    integer (kind=jpim), intent    (in) :: ksat 
    
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_fw
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_fw   , phys_t_fw  , phys_q_fw   , &
                                                                      &  phys_snow_fw , phys_rain_fw, &
                                                                      &  phys_csnow_fw , phys_crain_fw, phys_cwc_fw , &
                                                                      &  phys_cic_fw , phys_cc_fw    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm , &
                                                                      &  phys_tsfc_fw, phys_lat, phys_elevation   
    real    (kind=jprb), intent    (in), dimension (kproma,kchannels) :: prad_zen
    real    (kind=jprb), intent    (in), dimension (kproma)           :: prad_azi

    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_tl
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_tl   , phys_t_tl  , phys_q_tl  , &
                                                                      &  phys_snow_tl , phys_rain_tl, &
                                                                      &  phys_csnow_tl, phys_crain_tl, phys_cwc_tl, &
                                                                      &  phys_cic_tl , phys_cc_tl    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_tl , phys_q2m_tl, &
                                                                      &  phys_u10_tl , phys_v10_tl, &
                                                                      &  phys_tsfc_tl       
    real    (kind=jprb), intent    (in), dimension (kproma)           :: pcfrac_fw, pcfrac_tl

    real    (kind=jprb), intent    (in), dimension (kproma,kchannels)           :: prad_ee_fw  
    logical (kind=jplm), intent   (in)                                 :: lrevised_azimuth
  
!INTF_END

!* LOCAL       
    real    (kind=jprb), dimension (kproma,kflevg+1)  :: zphys_ph_ad
    real    (kind=jprb), dimension (kproma,kflevg)    :: zphys_p_ad   , zphys_t_ad  , zphys_q_ad   , &
                                                      &  zphys_snow_ad , zphys_rain_ad, &
                                                      &  zphys_csnow_ad, zphys_crain_ad, zphys_cwc_ad , &
                                                      &  zphys_cic_ad , zphys_cc_ad    
    real    (kind=jprb), dimension (kproma)           :: zphys_t2m_ad , zphys_q2m_ad, &
                                                      &  zphys_u10_ad , zphys_v10_ad, &
                                                      &  zphys_tsfc_ad, zcfrac_ad           
    real    (kind=jprb), dimension (kproma,kchannels) :: zrad_tb_fw, zrad_tb_tl, zrad_tb_ad
    real    (kind=jprb), dimension (kproma,kchannels) :: zrad_tb_tl_clr, zrad_tb_ad_clr
 

!* OTHER 
    real    (kind=jprb) :: zdelta1, zdelta2, zz
    
    integer (kind=jpim), parameter :: jpks = kind (zz)                   
    integer (kind=jpim) :: i_lev, i_proma, i_chan
              
! adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
!#include "mwave_obsop_rttov_tl.intfb.h"
!#include "mwave_obsop_rttov_ad.intfb.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_ADTEST',0,zhook_handle)
 
    call mwave_obsop_rttov_tl (kflevg, kproma, kchannels,  & ! in: levels, profiles, max/ #channels        
      &  luse_channel, &  ! in: which channels to do computations for
      &  lrevised_azimuth, & 
      &  ksat         , & ! in: satellite ID
      &  phys_p_fw    , & ! in: pressure
      &  phys_ph_fw   , & ! in: pressure half levels
      &  phys_t_fw    , & ! in: temperature
      &  phys_q_fw    , & ! in: spec. humidity
      &  phys_rain_fw , & ! in: rain flux 
      &  phys_snow_fw , & ! in: snow flux
      &  phys_crain_fw, & ! in: rain flux 
      &  phys_csnow_fw, & ! in: snow flux
      &  phys_cwc_fw  , & ! in: cloud water content 
      &  phys_cic_fw  , & ! in: cloud ice content 
      &  phys_cc_fw   , & ! in: cloud coverage    
      &  phys_t2m_fw  , & ! in: 2m-temperature
      &  phys_q2m_fw  , & ! in: 2m-spec. humdity                            
      &  phys_u10_fw  , & ! in: 10m-u windspeed
      &  phys_v10_fw  , & ! in: 10m-v windspeed
      &  phys_tsfc_fw , & ! in: skin temperature      
      &  pcfrac_fw    , &  ! in: cloud fraction    
      &  phys_lsm     , & ! in: land fraction
      &  phys_lat    , &  ! in: latitude (degrees)
      &  phys_elevation, & ! in: elevation (metres)     
      &  prad_zen    , & ! in: satellite zenith angle
      &  prad_azi    , & ! in: satellite azimuth angle
      &  phys_p_tl   , &  ! in: pressure, TL
      &  phys_ph_tl  , &  ! in: pressure half levels, TL
      &  phys_t_tl   , &  ! in: temperature, TL
      &  phys_q_tl   , &  ! in: spec. humidity, TL
      &  phys_rain_tl, &  ! in: rain flux, TL 
      &  phys_snow_tl, &  ! in: snow flux, TL
      &  phys_crain_tl, &  ! in: rain flux, TL 
      &  phys_csnow_tl, &  ! in: snow flux, TL
      &  phys_cwc_tl , &  ! in: cloud water content, TL 
      &  phys_cic_tl , &  ! in: cloud ice content, TL 
      &  phys_cc_tl  , &  ! in: cloud coverage, TL    
      &  phys_t2m_tl , &  ! in: 2m-temperature, TL
      &  phys_q2m_tl , &  ! in: 2m-spec. humdity, TL                            
      &  phys_u10_tl , &  ! in: 10m-u windspeed, TL
      &  phys_v10_tl , &  ! in: 10m-v windspeed, TL
      &  phys_tsfc_tl, &  ! in: skin temperature, TL      
      &  pcfrac_tl   , &  ! in: cloud fraction TL     
      &  prad_ee_fw  , &  ! in:
      &  zrad_tb_fw  , &  ! out: TB's
      &  zrad_tb_tl  , &  ! out: TB's, TL        
      &  zrad_tb_tl_clr)  ! out: TB's, TL        
    zdelta1 = 0.0_jprb

    do i_proma = 1, kproma
       do i_chan = 1, kchannels
          zdelta1 = zdelta1 + (zrad_tb_tl (i_proma,i_chan)) ** 2.0_jprb
          zrad_tb_ad (i_proma,i_chan) = zrad_tb_tl (i_proma,i_chan)
          zrad_tb_ad_clr (i_proma,i_chan) = zrad_tb_tl_clr (i_proma,i_chan)
       enddo
    enddo

    zphys_p_ad   (:,:) = 0.0_jprb
    zphys_ph_ad  (:,:) = 0.0_jprb
    zphys_t_ad   (:,:) = 0.0_jprb
    zphys_q_ad   (:,:) = 0.0_jprb
    zphys_rain_ad (:,:) = 0.0_jprb
    zphys_snow_ad (:,:) = 0.0_jprb
    zphys_crain_ad (:,:) = 0.0_jprb
    zphys_csnow_ad (:,:) = 0.0_jprb
    zphys_cwc_ad (:,:) = 0.0_jprb
    zphys_cic_ad (:,:) = 0.0_jprb
    zphys_cc_ad  (:,:) = 0.0_jprb

    zphys_t2m_ad  (:) = 0.0_jprb
    zphys_q2m_ad  (:) = 0.0_jprb
    zphys_u10_ad  (:) = 0.0_jprb
    zphys_v10_ad  (:) = 0.0_jprb
    zphys_tsfc_ad (:) = 0.0_jprb
    zcfrac_ad    (:) = 0.0_jprb

    call mwave_obsop_rttov_ad (kflevg, kproma, kchannels,    & ! in: levels, profiles, max/ #channels        
      &  luse_channel, &  ! in: which channels to do computations for
      &  lrevised_azimuth, & 
      &  ksat         , & ! in: satellite/sensor
      &  phys_p_fw    , & ! in: pressure
      &  phys_ph_fw   , & ! in: pressure half levels
      &  phys_t_fw    , & ! in: temperature
      &  phys_q_fw    , & ! in: spec. humidity
      &  phys_rain_fw  , & ! in: rain 
      &  phys_snow_fw  , & ! in: snow 
      &  phys_crain_fw  , & ! in: rain 
      &  phys_csnow_fw  , & ! in: snow 
      &  phys_cwc_fw  , & ! in: cloud water content 
      &  phys_cic_fw  , & ! in: cloud ice content 
      &  phys_cc_fw   , & ! in: cloud coverage    
      &  phys_t2m_fw  , & ! in: 2m-temperature
      &  phys_q2m_fw  , & ! in: 2m-spec. humdity                            
      &  phys_u10_fw  , & ! in: 10m-u windspeed
      &  phys_v10_fw  , & ! in: 10m-v windspeed
      &  phys_tsfc_fw , & ! in: skin temperature     
      &  pcfrac_fw   , &  ! in: cloud fraction  
      &  phys_lsm    , & ! in: land fraction 
      &  phys_lat    , &  ! in: latitude (degrees)
      &  phys_elevation, & ! in: elevation (metres)     
      &  prad_zen     , & ! in: satellite zenith angle
      &  prad_azi     , & ! in: satellite azimuth angle
      &  zphys_p_ad   , & ! in: pressure, AD
      &  zphys_ph_ad  , & ! in: pressure half levels, AD
      &  zphys_t_ad   , & ! in: temperature, AD
      &  zphys_q_ad   , & ! in: spec. humidity, AD
      &  zphys_rain_ad , & ! in: rain  AD 
      &  zphys_snow_ad , & ! in: snow  AD
      &  zphys_crain_ad , & ! in: rain  AD 
      &  zphys_csnow_ad , & ! in: snow  AD
      &  zphys_cwc_ad , & ! in: cloud water content, AD 
      &  zphys_cic_ad , & ! in: cloud ice content, AD 
      &  zphys_cc_ad  , & ! in: cloud coverage, AD    
      &  zphys_t2m_ad , & ! in: 2m-temperature, AD
      &  zphys_q2m_ad , & ! in: 2m-spec. humdity, AD                            
      &  zphys_u10_ad , & ! in: 10m-u windspeed, AD
      &  zphys_v10_ad , & ! in: 10m-v windspeed, AD
      &  zphys_tsfc_ad, & ! in: skin temperature, AD      
      &  zcfrac_ad   , &  ! in: cloud fraction, AD
      &  prad_ee_fw  , &  ! in:
      &  zrad_tb_fw  , &  ! out: TB's
      &  zrad_tb_ad , &   ! out: TB's, AD    
      &  zrad_tb_ad_clr)  ! out: TB's, AD    
    
    zdelta2 = 0.0_jprb
    
    do i_proma = 1, kproma
       do i_lev = 1, kflevg
          zdelta2 = zdelta2 + phys_p_tl   (i_proma,i_lev) * zphys_p_ad   (i_proma,i_lev) &
                    + phys_ph_tl  (i_proma,i_lev) * zphys_ph_ad  (i_proma,i_lev) &
                    + phys_t_tl   (i_proma,i_lev) * zphys_t_ad   (i_proma,i_lev) &
                    + phys_q_tl   (i_proma,i_lev) * zphys_q_ad   (i_proma,i_lev) &
                    + phys_rain_tl (i_proma,i_lev) * zphys_rain_ad (i_proma,i_lev) &
                    + phys_snow_tl (i_proma,i_lev) * zphys_snow_ad (i_proma,i_lev) &
                    + phys_crain_tl (i_proma,i_lev) * zphys_crain_ad (i_proma,i_lev) &
                    + phys_csnow_tl (i_proma,i_lev) * zphys_csnow_ad (i_proma,i_lev) &
                    + phys_cwc_tl (i_proma,i_lev) * zphys_cwc_ad (i_proma,i_lev) &
                    + phys_cic_tl (i_proma,i_lev) * zphys_cic_ad (i_proma,i_lev) &
                    + phys_cc_tl  (i_proma,i_lev) * zphys_cc_ad  (i_proma,i_lev) 
       
       enddo
       
       zdelta2 = zdelta2 + phys_ph_tl (i_proma,kflevg+1) * zphys_ph_ad (i_proma,kflevg+1)
       
       zdelta2 = zdelta2 + phys_t2m_tl  (i_proma) * zphys_t2m_ad  (i_proma) &
                       & + phys_q2m_tl  (i_proma) * zphys_q2m_ad  (i_proma) & 
                       & + phys_u10_tl  (i_proma) * zphys_u10_ad  (i_proma) & 
                       & + phys_v10_tl  (i_proma) * zphys_v10_ad  (i_proma) & 
                       & + phys_tsfc_tl (i_proma) * zphys_tsfc_ad (i_proma) &
                       & + pcfrac_tl (i_proma) * zcfrac_ad (i_proma) 

    enddo

    if (zdelta1 == 0.0_JPRB) then
      zz = 1.0_JPRB
    else
      zz = zdelta1
    endif
    zz = abs(real(real(zdelta1,jpks)-real(zdelta2,jpks),jpks)/epsilon(zz)/zz)
   
    write (NULERR,*) 'MWAVE_OBSOP_RTTOV_ADTEST: ', zdelta1, zdelta2, zz
    
    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_ADTEST',1,zhook_handle)        
    
    END SUBROUTINE mwave_obsop_rttov_adtest
