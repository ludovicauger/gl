    SUBROUTINE mwave_obsop_rttov_adtest (kflevg, kproma, kchannels,        & ! in: levels, profiles, max/ #channels        
                                      &  nchannels   , &                     ! in: dimensions
                                      &  ksat,                             & ! in: satellite index
                                      &  phys_p_fw   , &                     ! in: pressure
                                      &  phys_ph_fw  , &                     ! in: pressure half levels
                                      &  phys_t_fw   , &                     ! in: temperature
                                      &  phys_q_fw   , &                     ! in: spec. humidity
                                      &  phys_rfl_fw , &                     ! in: rain flux 
                                      &  phys_sfl_fw , &                     ! in: snow flux
                                      &  phys_cwc_fw , &                     ! in: cloud water content 
                                      &  phys_cic_fw , &                     ! in: cloud ice content 
                                      &  phys_cc_fw  , &                     ! in: cloud coverage    
                                      &  phys_t2m_fw , &                     ! in: 2m-temperature
                                      &  phys_q2m_fw , &                     ! in: 2m-spec. humdity                            
                                      &  phys_u10_fw , &                     ! in: 10m-u windspeed
                                      &  phys_v10_fw , &                     ! in: 10m-v windspeed
                                      &  phys_lsm_fw , &                     ! in: land fraction
                                      &  phys_psfc_fw, &                     ! in: surface pressure
                                      &  phys_tsfc_fw, &                     ! in: skin temperature
                                      &  prad_zen_fw)                        ! in: satellite zenith angle

!**** Adjoint test of observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    March 2006

!     1. Set TL input perturbations
!     2. Call RTTOV-SCATT-TL
!     3. Set AD input perturbations
!     4. Call RTTOV-SCATT-AD
!     5. Compare scalar products
 
!     MWAVE_OBSOP_RTTOV_ADTEST can be called from MWAVE_OBSOP (ifs/mwave)

!     Modifications:
!
!     21-Nov-2007   Alan Geer   RTTOV9 compatible
!     25-Apr-2008   Alan Geer   Extension to multiple sensors

!**** MODULES
    use yomlun     , only: nulout, nulerr      

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook,   dr_hook

!* IFS
    use mwave_const, only: coef_rttov
    
    use rttov_types, only: rttov_coef          
			 
    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: kflevg, kproma, kchannels
    integer (kind=jpim), intent    (in) :: nchannels
    integer (kind=jpim), intent    (in) :: ksat 
    
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_fw
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_fw   , phys_t_fw  , phys_q_fw   , &
                                                                      &  phys_sfl_fw , phys_rfl_fw, phys_cwc_fw , &
                                                                      &  phys_cic_fw , phys_cc_fw    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm_fw , &
                                                                      &  phys_psfc_fw, phys_tsfc_fw   
    real    (kind=jprb), intent    (in), dimension (kproma)           :: prad_zen_fw   

!* LOCAL								          
    real    (kind=jprb), dimension (kproma,kflevg+1)  :: zphys_ph_ad
    real    (kind=jprb), dimension (kproma,kflevg)    :: zphys_p_ad   , zphys_t_ad  , zphys_q_ad   , &
                                                      &  zphys_sfl_ad , zphys_rfl_ad, zphys_cwc_ad , &
                                                      &  zphys_cic_ad , zphys_cc_ad    
    real    (kind=jprb), dimension (kproma)           :: zphys_t2m_ad , zphys_q2m_ad, &
                                                      &  zphys_u10_ad , zphys_v10_ad, &
                                                      &  zphys_psfc_ad, zphys_tsfc_ad       
    real    (kind=jprb), dimension (kproma,kflevg+1)  :: zphys_ph_tl
    real    (kind=jprb), dimension (kproma,kflevg)    :: zphys_p_tl   , zphys_t_tl  , zphys_q_tl   , &
                                                      &  zphys_sfl_tl , zphys_rfl_tl, zphys_cwc_tl , &
                                                      &  zphys_cic_tl , zphys_cc_tl    
    real    (kind=jprb), dimension (kproma)           :: zphys_t2m_tl , zphys_q2m_tl, &
                                                      &  zphys_u10_tl , zphys_v10_tl, &
                                                      &  zphys_psfc_tl, zphys_tsfc_tl       
    real    (kind=jprb), dimension (kproma,kchannels) :: zrad_tb_fw, zrad_tb_tl, zrad_tb_ad
   
!* RTTOV/RTTOVSCATT                
    type (rttov_coef), pointer :: coef_pointer         
    
    real    (kind=jprb) :: emissivity_fw  (nchannels) 

    integer (kind=jpim) :: frequencies   (nchannels) 
    integer (kind=jpim) :: channels      (nchannels)
    integer (kind=jpim) :: lprofiles     (nchannels)
    logical             :: calcemiss     (nchannels)

!* OTHER 
    real    (kind=jprb) :: zdelta1, zdelta2, zz, zeps
    
    integer (kind=jpim), parameter :: jpks = kind (zz)                   
    integer (kind=jpim) :: i_lev, i_proma, i_chan
              
! adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_scatt_setupindex.h"
!#include "mwave_obsop_rttov_tl.h"
!#include "mwave_obsop_rttov_ad.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_ADTEST',0,zhook_handle)
    
    zeps = 0.001_jprb

!* Set-up
    coef_pointer => coef_rttov(ksat)

!* Set index arrays
    call rttov_scatt_setupindex (kproma, kchannels, coef_pointer    , &
                        & nchannels, &
                        & channels                       , & 
                        & lprofiles                      , & 
                        & frequencies)       

!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma
       zphys_p_tl   (i_proma,1:kflevg)   = phys_p_fw   (i_proma,1:kflevg)   * zeps
       zphys_ph_tl  (i_proma,1:kflevg+1) = phys_ph_fw  (i_proma,1:kflevg+1) * zeps
       zphys_t_tl   (i_proma,1:kflevg)   = phys_t_fw   (i_proma,1:kflevg)   * zeps
       zphys_q_tl   (i_proma,1:kflevg)   = phys_q_fw   (i_proma,1:kflevg)   * zeps
       zphys_rfl_tl (i_proma,1:kflevg)   = phys_rfl_fw (i_proma,1:kflevg)   * zeps
       zphys_sfl_tl (i_proma,1:kflevg)   = phys_sfl_fw (i_proma,1:kflevg)   * zeps
       zphys_cwc_tl (i_proma,1:kflevg)   = phys_cwc_fw (i_proma,1:kflevg)   * zeps
       zphys_cic_tl (i_proma,1:kflevg)   = phys_cic_fw (i_proma,1:kflevg)   * zeps
       zphys_cc_tl  (i_proma,1:kflevg)   = phys_cc_fw  (i_proma,1:kflevg)   * zeps
         
       zphys_t2m_tl  (i_proma) = phys_t2m_fw  (i_proma) * zeps
       zphys_q2m_tl  (i_proma) = phys_q2m_fw  (i_proma) * zeps                         
       zphys_u10_tl  (i_proma) = phys_u10_fw  (i_proma) * zeps
       zphys_v10_tl  (i_proma) = phys_v10_fw  (i_proma) * zeps
       zphys_psfc_tl (i_proma) = phys_psfc_fw (i_proma) * zeps
       zphys_tsfc_tl (i_proma) = phys_tsfc_fw (i_proma) * zeps   
    enddo

    call mwave_obsop_rttov_tl (kflevg, kproma, kchannels,  & ! in: levels, profiles, max/ #channels        
                            &  nchannels    , &                    ! in: dimensions
                            &  ksat         , &                    ! in: satellite ID
                            &  phys_p_fw    , &                    ! in: pressure
                            &  phys_ph_fw   , &                    ! in: pressure half levels
                            &  phys_t_fw    , &                    ! in: temperature
                            &  phys_q_fw    , &                    ! in: spec. humidity
                            &  phys_rfl_fw  , &                    ! in: rain flux 
                            &  phys_sfl_fw  , &                    ! in: snow flux
                            &  phys_cwc_fw  , &                    ! in: cloud water content 
                            &  phys_cic_fw  , &                    ! in: cloud ice content 
                            &  phys_cc_fw   , &                    ! in: cloud coverage    
                            &  phys_t2m_fw  , &                    ! in: 2m-temperature
                            &  phys_q2m_fw  , &                    ! in: 2m-spec. humdity                            
                            &  phys_u10_fw  , &                    ! in: 10m-u windspeed
                            &  phys_v10_fw  , &                    ! in: 10m-v windspeed
                            &  phys_lsm_fw  , &                    ! in: land fraction
                            &  phys_psfc_fw , &                    ! in: surface pressure
                            &  phys_tsfc_fw , &                    ! in: skin temperature      
                            &  prad_zen_fw  , &                    ! in: satellite zenith angle
                            &  zphys_p_tl   , &                    ! in: pressure, TL
                            &  zphys_ph_tl  , &                    ! in: pressure half levels, TL
                            &  zphys_t_tl   , &                    ! in: temperature, TL
                            &  zphys_q_tl   , &                    ! in: spec. humidity, TL
                            &  zphys_rfl_tl , &                    ! in: rain flux, TL 
                            &  zphys_sfl_tl , &                    ! in: snow flux, TL
                            &  zphys_cwc_tl , &                    ! in: cloud water content, TL 
                            &  zphys_cic_tl , &                    ! in: cloud ice content, TL 
                            &  zphys_cc_tl  , &                    ! in: cloud coverage, TL    
                            &  zphys_t2m_tl , &                    ! in: 2m-temperature, TL
                            &  zphys_q2m_tl , &                    ! in: 2m-spec. humdity, TL                            
                            &  zphys_u10_tl , &                    ! in: 10m-u windspeed, TL
                            &  zphys_v10_tl , &                    ! in: 10m-v windspeed, TL
                            &  zphys_psfc_tl, &                    ! in: surface pressure, TL
                            &  zphys_tsfc_tl, &                    ! in: skin temperature, TL      
                            &  zrad_tb_fw  , &                     ! out: TB's
                            &  zrad_tb_tl)                         ! out: TB's, TL        
    zdelta1 = 0.0_jprb
    
    do i_proma = 1, kproma
       do i_chan = 1, kchannels
          zdelta1 = zdelta1 + (zrad_tb_tl (i_proma,i_chan)) ** 2.0_jprb
	  
	  zrad_tb_ad (i_proma,i_chan) = zrad_tb_tl (i_proma,i_chan)
       enddo
    enddo
    
    zphys_p_ad   (:,:) = 0.0_jprb
    zphys_ph_ad  (:,:) = 0.0_jprb
    zphys_t_ad   (:,:) = 0.0_jprb
    zphys_q_ad   (:,:) = 0.0_jprb
    zphys_rfl_ad (:,:) = 0.0_jprb
    zphys_sfl_ad (:,:) = 0.0_jprb
    zphys_cwc_ad (:,:) = 0.0_jprb
    zphys_cic_ad (:,:) = 0.0_jprb
    zphys_cc_ad  (:,:) = 0.0_jprb
         
    zphys_t2m_ad  (:) = 0.0_jprb
    zphys_q2m_ad  (:) = 0.0_jprb
    zphys_u10_ad  (:) = 0.0_jprb
    zphys_v10_ad  (:) = 0.0_jprb
    zphys_psfc_ad (:) = 0.0_jprb
    zphys_tsfc_ad (:) = 0.0_jprb
    
    call mwave_obsop_rttov_ad (kflevg, kproma, kchannels,    & ! in: levels, profiles, max/ #channels        
                            &  nchannels    , &                    ! in: dimensions
                            &  ksat         , &                    ! in: satellite/sensor
                            &  phys_p_fw    , &                    ! in: pressure
                            &  phys_ph_fw   , &                    ! in: pressure half levels
                            &  phys_t_fw    , &                    ! in: temperature
                            &  phys_q_fw    , &                    ! in: spec. humidity
                            &  phys_rfl_fw  , &                    ! in: rain flux 
                            &  phys_sfl_fw  , &                    ! in: snow flux
                            &  phys_cwc_fw  , &                    ! in: cloud water content 
                            &  phys_cic_fw  , &                    ! in: cloud ice content 
                            &  phys_cc_fw   , &                    ! in: cloud coverage    
                            &  phys_t2m_fw  , &                    ! in: 2m-temperature
                            &  phys_q2m_fw  , &                    ! in: 2m-spec. humdity                            
                            &  phys_u10_fw  , &                    ! in: 10m-u windspeed
                            &  phys_v10_fw  , &                    ! in: 10m-v windspeed
                            &  phys_lsm_fw  , &                    ! in: land fraction
                            &  phys_psfc_fw , &                    ! in: surface pressure
                            &  phys_tsfc_fw , &                    ! in: skin temperature      
                            &  prad_zen_fw  , &                    ! in: satellite zenith angle
                            &  zphys_p_ad   , &                    ! in: pressure, AD
                            &  zphys_ph_ad  , &                    ! in: pressure half levels, AD
                            &  zphys_t_ad   , &                    ! in: temperature, AD
                            &  zphys_q_ad   , &                    ! in: spec. humidity, AD
                            &  zphys_rfl_ad , &                    ! in: rain flux, AD 
                            &  zphys_sfl_ad , &                    ! in: snow flux, AD
                            &  zphys_cwc_ad , &                    ! in: cloud water content, AD 
                            &  zphys_cic_ad , &                    ! in: cloud ice content, AD 
                            &  zphys_cc_ad  , &                    ! in: cloud coverage, AD    
                            &  zphys_t2m_ad , &                    ! in: 2m-temperature, AD
                            &  zphys_q2m_ad , &                    ! in: 2m-spec. humdity, AD                            
                            &  zphys_u10_ad , &                    ! in: 10m-u windspeed, AD
                            &  zphys_v10_ad , &                    ! in: 10m-v windspeed, AD
                            &  zphys_psfc_ad, &                    ! in: surface pressure, AD
                            &  zphys_tsfc_ad, &                    ! in: skin temperature, AD      
                            &  zrad_tb_fw  , &                     ! out: TB's
                            &  zrad_tb_ad)                         ! out: TB's, AD    
    
    zdelta2 = 0.0_jprb
    
    do i_proma = 1, kproma
       do i_lev = 1, kflevg
          zdelta2 = zdelta2 + zphys_p_tl   (i_proma,i_lev) * zphys_p_ad   (i_proma,i_lev) &
	                    + zphys_ph_tl  (i_proma,i_lev) * zphys_ph_ad  (i_proma,i_lev) &
	                    + zphys_t_tl   (i_proma,i_lev) * zphys_t_ad   (i_proma,i_lev) &
	                    + zphys_q_tl   (i_proma,i_lev) * zphys_q_ad   (i_proma,i_lev) &
	                    + zphys_rfl_tl (i_proma,i_lev) * zphys_rfl_ad (i_proma,i_lev) &
	                    + zphys_sfl_tl (i_proma,i_lev) * zphys_sfl_ad (i_proma,i_lev) &
	                    + zphys_cwc_tl (i_proma,i_lev) * zphys_cwc_ad (i_proma,i_lev) &
	                    + zphys_cic_tl (i_proma,i_lev) * zphys_cic_ad (i_proma,i_lev) &
	                    + zphys_cc_tl  (i_proma,i_lev) * zphys_cc_ad  (i_proma,i_lev) 
       
       enddo
       
       zdelta2 = zdelta2 + zphys_ph_tl (i_proma,kflevg+1) * zphys_ph_ad (i_proma,kflevg+1)
       
       zdelta2 = zdelta2 + zphys_t2m_tl  (i_proma) * zphys_t2m_ad  (i_proma) &
                       & + zphys_q2m_tl  (i_proma) * zphys_q2m_ad  (i_proma) & 
                       & + zphys_u10_tl  (i_proma) * zphys_u10_ad  (i_proma) & 
                       & + zphys_v10_tl  (i_proma) * zphys_v10_ad  (i_proma) & 
                       & + zphys_psfc_tl (i_proma) * zphys_psfc_ad (i_proma) &
                       & + zphys_tsfc_tl (i_proma) * zphys_tsfc_ad (i_proma) 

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
