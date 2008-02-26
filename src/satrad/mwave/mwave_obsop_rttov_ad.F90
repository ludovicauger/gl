    SUBROUTINE mwave_obsop_rttov_ad (kflevg, kproma, kchannels, kchan, & ! in: levels, profiles, max/ #channels        
                                  &  nfrequencies, nchannels, nbtout , & ! in: dimensions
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
                                  &  phys_tsfc_fw, &                     ! in: skin temperature      
                                  &  phys_p_ad   , &                     ! in: pressure, AD
                                  &  phys_ph_ad  , &                     ! in: pressure half levels, AD
                                  &  phys_t_ad   , &                     ! in: temperature, AD
                                  &  phys_q_ad   , &                     ! in: spec. humidity, AD
                                  &  phys_rfl_ad , &                     ! in: rain flux, AD 
                                  &  phys_sfl_ad , &                     ! in: snow flux, AD
                                  &  phys_cwc_ad , &                     ! in: cloud water content, AD 
                                  &  phys_cic_ad , &                     ! in: cloud ice content, AD 
                                  &  phys_cc_ad  , &                     ! in: cloud coverage, AD    
                                  &  phys_t2m_ad , &                     ! in: 2m-temperature, AD
                                  &  phys_q2m_ad , &                     ! in: 2m-spec. humdity, AD                            
                                  &  phys_u10_ad , &                     ! in: 10m-u windspeed, AD
                                  &  phys_v10_ad , &                     ! in: 10m-v windspeed, AD
                                  &  phys_lsm_ad , &                     ! in: land fraction, AD
                                  &  phys_tsfc_ad, &                     ! in: skin temperature, AD      
                                  &  prad_tb_fw  , &                     ! out: TB's
                                  &  prad_tb_ad)                         ! out: TB's, AD

!**** Adjoint of observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for channels, frequencies, polarizations
!     2. Set up RTTOV arrays
!     3. Interpolate T,q-profiles to RTTOV levels
!     4. Call RTTOVSCATT
!     5. Call RTTOVSCATTAD
!     6. Interpolate T,q-gradient profiles to RTTOV levels

!     MWAVE_OBSOP_RTTOV_AD is called from MWAVE_OBSOP_AD (ifs/mwave)

!     Modifications:
!

!**** MODULES
    use yomlun     , only: nulout, nulerr      

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook,   dr_hook

!* IFS
    use mwave_const, only: zenangle, fastem_ocean, fastem_land_coeff, &
                         & coef_rttov, coef_scatt
    
    use rttov_const, only: errorstatus_success , errorstatus_fatal, &
                         & npolar_return       , npolar_compute
    use rttov_types, only: rttov_coef          , &
                         & rttov_scatt_coef    , &
                         & profile_type        , &
                         & profile_cloud_type  , &
                         & radiance_cloud_type , &
                         & transmission_type
    use mod_cparam , only: q_mixratio_to_ppmv
  
    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: kflevg, kproma, kchannels
    integer (kind=jpim), intent    (in) :: nfrequencies, nchannels, nbtout
    
    integer (kind=jpim), intent    (in), dimension (kproma) :: kchan
    
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_fw
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_fw   , phys_t_fw  , phys_q_fw  , &
                                                                      &  phys_sfl_fw , phys_rfl_fw, phys_cwc_fw, &
                                                                      &  phys_cic_fw , phys_cc_fw    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm_fw, &
                                                                      &  phys_tsfc_fw       
    real    (kind=jprb), intent (inout), dimension (kproma,kflevg+1)  :: phys_ph_ad
    real    (kind=jprb), intent (inout), dimension (kproma,kflevg)    :: phys_p_ad   , phys_t_ad  , phys_q_ad  , &
                                                                      &  phys_sfl_ad , phys_rfl_ad, phys_cwc_ad, &
                                                                      &  phys_cic_ad , phys_cc_ad    
    real    (kind=jprb), intent (inout), dimension (kproma)           :: phys_t2m_ad , phys_q2m_ad, &
                                                                      &  phys_u10_ad , phys_v10_ad, phys_lsm_ad, &
                                                                      &  phys_tsfc_ad       
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tb_fw
    real    (kind=jprb), intent (inout), dimension (kproma,kchannels) :: prad_tb_ad 
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)              :: profiles_fw     (kproma)
    type (profile_cloud_type)        :: cld_profiles_fw (kproma)
    type (radiance_cloud_type)       :: radiance_fw             
    type (profile_type)              :: profiles_ad     (kproma)
    type (profile_cloud_type)        :: cld_profiles_ad (kproma)
    type (radiance_cloud_type)       :: radiance_ad    
             
    type (rttov_coef      ), pointer :: coef_pointer         
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   
!* FW
    real (Kind=jprb), target :: p__p   (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: p__t   (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: p__q   (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: p__o3  (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: p__clw (coef_rttov%nlevels,kproma)

    real (Kind=jprb), target :: cp__p    (kflevg,kproma)
    real (Kind=jprb), target :: cp__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp__t    (kflevg,kproma)
    real (Kind=jprb), target :: cp__q    (kflevg,kproma)
    real (Kind=jprb), target :: cp__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp__sp   (kflevg,kproma)

    real (Kind=jprb), target :: r__clear_out  (nbtout)
    real (Kind=jprb), target :: r__out        (nbtout)
    real (Kind=jprb), target :: r__out_clear  (nbtout)
    real (Kind=jprb), target :: r__total_out  (nbtout)
    real (Kind=jprb), target :: r__clear      (nchannels)
    real (Kind=jprb), target :: r__cloudy     (nchannels)
    real (Kind=jprb), target :: r__total      (nchannels)
    real (Kind=jprb), target :: r__bt         (nchannels)
    real (Kind=jprb), target :: r__bt_clear   (nchannels)
    real (Kind=jprb), target :: r__upclear    (nchannels)
    real (Kind=jprb), target :: r__dnclear    (nchannels)
    real (Kind=jprb), target :: r__reflclear  (nchannels)
    real (Kind=jprb), target :: r__overcast   (kflevg,nchannels)
    real (Kind=jprb), target :: r__downcld    (kflevg,nchannels)
!* TL    
    real (Kind=jprb), target :: pad__p   (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: pad__t   (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: pad__q   (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: pad__o3  (coef_rttov%nlevels,kproma)
    real (Kind=jprb), target :: pad__clw (coef_rttov%nlevels,kproma)

    real (Kind=jprb), target :: cpad__p    (kflevg,kproma)
    real (Kind=jprb), target :: cpad__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cpad__t    (kflevg,kproma)
    real (Kind=jprb), target :: cpad__q    (kflevg,kproma)
    real (Kind=jprb), target :: cpad__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cpad__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cpad__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cpad__rain (kflevg,kproma)
    real (Kind=jprb), target :: cpad__sp   (kflevg,kproma)

    real (Kind=jprb), target :: rad__clear_out  (nbtout)
    real (Kind=jprb), target :: rad__out        (nbtout)
    real (Kind=jprb), target :: rad__out_clear  (nbtout)
    real (Kind=jprb), target :: rad__total_out  (nbtout)
    real (Kind=jprb), target :: rad__clear      (nchannels)
    real (Kind=jprb), target :: rad__cloudy     (nchannels)
    real (Kind=jprb), target :: rad__total      (nchannels)
    real (Kind=jprb), target :: rad__bt         (nchannels)
    real (Kind=jprb), target :: rad__bt_clear   (nchannels)
    real (Kind=jprb), target :: rad__upclear    (nchannels)
    real (Kind=jprb), target :: rad__dnclear    (nchannels)
    real (Kind=jprb), target :: rad__reflclear  (nchannels)
    real (Kind=jprb), target :: rad__overcast   (kflevg,nchannels)
    real (Kind=jprb), target :: rad__downcld    (kflevg,nchannels)
    
    real    (kind=jprb) :: emissivity_fw  (nchannels) 
    real    (kind=jprb) :: emissivity_ad  (nchannels) 

    integer (kind=jpim) :: polarisations (nchannels,3)
    integer (kind=jpim) :: frequencies   (nchannels) 
    integer (kind=jpim) :: channels      (nfrequencies)
    integer (kind=jpim) :: lprofiles     (nfrequencies)
    integer (kind=jpim) :: lsprofiles    (nchannels)
    logical             :: calcemiss     (nchannels)

!* OTHER                      
    integer (kind=jpim) :: errorstatus (kproma)
    integer (kind=jpim) :: i_proma, i_chan, i_btout
              
!* Adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_intex.h"
#include "rttov_intex_ad.h"
#include "rttov_scatt.h"
#include "rttov_scatt_ad.h"
#include "mwave_rttov_ind.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_AD',0,zhook_handle)

!* Set-up
    errorstatus (:) = errorstatus_success

    coef_pointer       => coef_rttov
    scatt_coef_pointer => coef_scatt    

!* Set index arrays
    call mwave_rttov_ind (kproma, kchan, coef_pointer    , &
                        & nfrequencies, nchannels, nbtout, &
                        & lprofiles                      , & 
                        & lsprofiles                     , & 
                        & channels                       , & 
                        & frequencies                    , & 
                        & polarisations                  , & 
                        & emissivity_fw)       

    calcemiss (1:nchannels) = emissivity_fw (1:nchannels) < 0.01_JPRB
    
!*  RTTOV/RTTOVSCATT arrays
    do i_proma = 1, kproma
       profiles_fw (i_proma) % nlevels = coef_rttov % nlevels 
       profiles_fw (i_proma) % p   => p__p   (:,i_proma)  
       profiles_fw (i_proma) % t   => p__t   (:,i_proma) 
       profiles_fw (i_proma) % q   => p__q   (:,i_proma) 
       profiles_fw (i_proma) % o3  => p__o3  (:,i_proma) 
       profiles_fw (i_proma) % clw => p__clw (:,i_proma)

       cld_profiles_fw (i_proma) % nlevels = kflevg 
       cld_profiles_fw (i_proma) % p   => cp__p    (:,i_proma)
       cld_profiles_fw (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles_fw (i_proma) % t   => cp__t    (:,i_proma)
       cld_profiles_fw (i_proma) % q   => cp__q    (:,i_proma)
       cld_profiles_fw (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles_fw (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles_fw (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles_fw (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles_fw (i_proma) % sp  => cp__sp   (:,i_proma)
       
       profiles_ad (i_proma) % nlevels = coef_rttov % nlevels 
       profiles_ad (i_proma) % p   => pad__p   (:,i_proma)  
       profiles_ad (i_proma) % t   => pad__t   (:,i_proma) 
       profiles_ad (i_proma) % q   => pad__q   (:,i_proma) 
       profiles_ad (i_proma) % o3  => pad__o3  (:,i_proma) 
       profiles_ad (i_proma) % clw => pad__clw (:,i_proma)

       cld_profiles_ad (i_proma) % nlevels = kflevg 
       cld_profiles_ad (i_proma) % p   => cpad__p    (:,i_proma)
       cld_profiles_ad (i_proma) % ph  => cpad__ph   (:,i_proma)
       cld_profiles_ad (i_proma) % t   => cpad__t    (:,i_proma)
       cld_profiles_ad (i_proma) % q   => cpad__q    (:,i_proma)
       cld_profiles_ad (i_proma) % cc  => cpad__cc   (:,i_proma)
       cld_profiles_ad (i_proma) % clw => cpad__clw  (:,i_proma)
       cld_profiles_ad (i_proma) % ciw => cpad__ciw  (:,i_proma)
       cld_profiles_ad (i_proma) % rain=> cpad__rain (:,i_proma)
       cld_profiles_ad (i_proma) % sp  => cpad__sp   (:,i_proma)
    enddo
       
    radiance_fw % clear_out   => r__clear_out
    radiance_fw % out         => r__out
    radiance_fw % out_clear   => r__out_clear
    radiance_fw % total_out   => r__total_out
    radiance_fw % clear       => r__clear
    radiance_fw % cloudy      => r__cloudy
    radiance_fw % total       => r__total
    radiance_fw % bt          => r__bt
    radiance_fw % bt_clear    => r__bt_clear
    radiance_fw % upclear     => r__upclear
    radiance_fw % dnclear     => r__dnclear
    radiance_fw % reflclear   => r__reflclear
    radiance_fw % overcast    => r__overcast
    radiance_fw % downcld     => r__downcld

    radiance_ad % clear_out   => rad__clear_out
    radiance_ad % out         => rad__out
    radiance_ad % out_clear   => rad__out_clear
    radiance_ad % total_out   => rad__total_out
    radiance_ad % clear       => rad__clear
    radiance_ad % cloudy      => rad__cloudy
    radiance_ad % total       => rad__total
    radiance_ad % bt          => rad__bt
    radiance_ad % bt_clear    => rad__bt_clear
    radiance_ad % upclear     => rad__upclear
    radiance_ad % dnclear     => rad__dnclear
    radiance_ad % reflclear   => rad__reflclear
    radiance_ad % overcast    => rad__overcast
    radiance_ad % downcld     => rad__downcld

!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma
!*** Forward Part    
       profiles_fw (i_proma) % p   (:) = coef_rttov % ref_prfl_p (:)
       profiles_fw (i_proma) % clw (:) = 0.0_JPRB   
       profiles_fw (i_proma) % o3  (:) = 1.0e-7_JPRB   
       
       profiles_fw (i_proma) % s2m % p = phys_ph_fw  (i_proma,kflevg+1) / 100.0_JPRB
       profiles_fw (i_proma) % s2m % q = phys_q2m_fw (i_proma) * q_mixratio_to_ppmv
       profiles_fw (i_proma) % s2m % o = 0.0_JPRB
       profiles_fw (i_proma) % s2m % t = phys_t2m_fw (i_proma) 
       profiles_fw (i_proma) % s2m % u = phys_u10_fw (i_proma) 
       profiles_fw (i_proma) % s2m % v = phys_v10_fw (i_proma)
       
       profiles_fw (i_proma) % skin % surftype   = int (1.0_JPRB - phys_lsm_fw (i_proma))   
       profiles_fw (i_proma) % skin % t          = phys_tsfc_fw (i_proma) 
       profiles_fw (i_proma) % skin % fastem (:) = fastem_land_coeff (:)

       profiles_fw (i_proma) % ozone_data = .false. ! warning
       profiles_fw (i_proma) % co2_data   = .false.
       profiles_fw (i_proma) % clw_data   = .false.
       profiles_fw (i_proma) % zenangle   = zenangle
       profiles_fw (i_proma) % azangle    =   0.0_JPRB  ! default value
       profiles_fw (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_fw (i_proma) % cfraction  =   0.0_JPRB  ! default value

!* Control variable + other fields 
       cld_profiles_fw (i_proma) % ph   (1:kflevg+1) = phys_ph_fw  (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_fw (i_proma) % p    (1:kflevg)   = phys_p_fw   (i_proma,1:kflevg)   / 100.0_JPRB
       cld_profiles_fw (i_proma) % t    (1:kflevg)   = phys_t_fw   (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % q    (1:kflevg)   = phys_q_fw   (i_proma,1:kflevg) * q_mixratio_to_ppmv
       cld_profiles_fw (i_proma) % rain (1:kflevg)   = phys_rfl_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % sp   (1:kflevg)   = phys_sfl_fw (i_proma,1:kflevg)                                          
       cld_profiles_fw (i_proma) % clw  (1:kflevg)   = phys_cwc_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % ciw  (1:kflevg)   = phys_cic_fw (i_proma,1:kflevg)                                        
       cld_profiles_fw (i_proma) % cc   (1:kflevg)   = phys_cc_fw  (i_proma,1:kflevg)
    
!* Interpolate input profile to rttov pressure levels
       call rttov_intex (kflevg                            , &                        
                      &  coef_rttov%nlevels                , &             
                      &  cld_profiles_fw (i_proma) % p     , &   
                      &  profiles_fw     (i_proma) % p     , &   
                      &  cld_profiles_fw (i_proma) % t     , &   
                      &  profiles_fw     (i_proma) % t)
     
       call rttov_intex (kflevg                            , &
                      &  coef_rttov%nlevels                , &
                      &  cld_profiles_fw (i_proma) % p     , &
                      &  profiles_fw     (i_proma) % p     , &
                      &  cld_profiles_fw (i_proma) % q     , &   
                      &  profiles_fw     (i_proma) % q)
    end do    

!* RTTOVSCATT
    call rttov_scatt    (errorstatus,        &! out
                       & kflevg,             &! in
                       & coef_rttov%nlevels, &! in
                       & nfrequencies,       &! in
                       & nchannels,          &! in
                       & nbtout,             &! in
                       & kproma,             &! in
                       & polarisations,      &! in
                       & channels,           &! in
                       & frequencies,        &! in
                       & lprofiles,          &! in
                       & lsprofiles,         &! in
                       & profiles_fw,        &! inout  
                       & cld_profiles_fw,    &! in
                       & coef_pointer,       &! in
                       & scatt_coef_pointer, &! in
                       & calcemiss,          &! in
                       & emissivity_fw,      &! inout
                       & radiance_fw)         ! inout 
		      
    do i_btout = 1, nbtout
       i_proma = lsprofiles (i_btout)
       i_chan  = channels   (i_btout)   ! works only for RTTOV-7 coeff. files b/c nchannels=nfrequencies!!!
    
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'MWAVE_OBSOP_RTTOV_AD: rttov_scatt error for BT', i_btout
       endif        
        
       prad_tb_fw (i_proma,i_chan) = radiance_fw % bt (i_btout)       
    end do    
    
!*** Adjoint Part  
    radiance_ad % clear_out (:)   = 0.0_JPRB
    radiance_ad % out       (:)   = 0.0_JPRB
    radiance_ad % out_clear (:)   = 0.0_JPRB
    radiance_ad % total_out (:)   = 0.0_JPRB
    radiance_ad % clear     (:)   = 0.0_JPRB
    radiance_ad % cloudy    (:)   = 0.0_JPRB
    radiance_ad % total     (:)   = 0.0_JPRB
    radiance_ad % bt        (:)   = 0.0_JPRB
    radiance_ad % bt_clear  (:)   = 0.0_JPRB
    radiance_ad % upclear   (:)   = 0.0_JPRB
    radiance_ad % dnclear   (:)   = 0.0_JPRB
    radiance_ad % reflclear (:)   = 0.0_JPRB
    radiance_ad % overcast  (:,:) = 0.0_JPRB
    radiance_ad % downcld   (:,:) = 0.0_JPRB
    
    emissivity_ad (1:nchannels) = 0.0_JPRB      
    
    do i_btout = 1, nbtout
       i_proma = lsprofiles (i_btout)
       i_chan  = channels   (i_btout)   ! works only for RTTOV-7 coeff. files b/c nchannels=nfrequencies!!!
       
       radiance_ad % bt (i_btout) = radiance_ad % bt (i_btout) + prad_tb_ad (i_proma,i_chan)
       prad_tb_ad (i_proma,i_chan) = 0.0_jprb
    end do    
    
!* Initialize increments for atmospheric variables
    do i_proma = 1, kproma    
       profiles_ad (i_proma) % ozone_Data = .False.  ! no meaning
       profiles_ad (i_proma) % co2_Data   = .False.  ! no meaning
       profiles_ad (i_proma) % clw_Data   = .False.  ! no meaning 
       profiles_ad (i_proma) % zenangle   = 0.0_JPRB ! no meaning
       profiles_ad (i_proma) % azangle    = 0.0_JPRB ! no meaning
       
       profiles_ad (i_proma) % p   (:)    = 0.0_JPRB 
       profiles_ad (i_proma) % t   (:)    = 0.0_JPRB  
       profiles_ad (i_proma) % o3  (:)    = 0.0_JPRB 
       profiles_ad (i_proma) % clw (:)    = 0.0_JPRB  
       profiles_ad (i_proma) % q   (:)    = 0.0_JPRB
    
!* Initialize increments for surface variables
       profiles_ad (i_proma) % s2m % t = 0.0_JPRB
       profiles_ad (i_proma) % s2m % q = 0.0_JPRB
       profiles_ad (i_proma) % s2m % o = 0.0_JPRB
       profiles_ad (i_proma) % s2m % p = 0.0_JPRB
       profiles_ad (i_proma) % s2m % u = 0.0_JPRB 
       profiles_ad (i_proma) % s2m % v = 0.0_JPRB

!* Initialize increments for skin variables
       profiles_ad (i_proma) % skin % surftype   = 0.0_JPRB
       profiles_ad (i_proma) % skin % t          = 0.0_JPRB
       profiles_ad (i_proma) % skin % fastem (:) = 0.0_JPRB

!* Initialize increments for cloud variables
       profiles_ad (i_proma) % ctp       = 0.0_JPRB
       profiles_ad (i_proma) % cfraction = 0.0_JPRB
 
!* Initialize increments for cloud variables
       cld_profiles_ad (i_proma) % p    (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % ph   (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % t    (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % q    (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % cc   (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % clw  (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % ciw  (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % rain (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % sp   (:) = 0.0_JPRB 
    end do 
         
!* RTTOVSCATT-AD
    call rttov_scatt_ad (errorstatus,        &! out
                       & kflevg,             &! in
                       & coef_rttov%nlevels, &! in
                       & nfrequencies,       &! in
                       & nchannels,          &! in
                       & nbtout,             &! in
                       & kproma,             &! in
                       & polarisations,      &! in
                       & channels,           &! in
                       & frequencies,        &! in
                       & lprofiles,          &! in
                       & lsprofiles,         &! in
                       & profiles_fw,        &! inout  
                       & cld_profiles_fw,    &! in
                       & coef_pointer,       &! in
                       & scatt_coef_pointer, &! in
                       & calcemiss,          &! in
                       & emissivity_fw,      &! inout
                       & profiles_ad,        &! in
                       & cld_profiles_ad,    &! in
                       & emissivity_ad,      &! inout
                       & radiance_fw,        &! inout
                       & radiance_ad )        ! inout 
		          
    emissivity_ad (1:nchannels) = 0.0_JPRB
    
    do i_proma = 1, kproma
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'MWAVE_OBSOP_RTTOV_AD: rttov_scatt_ad error for profile', i_proma
       endif	

!* convert (T,q)-input RTTOV profiles to model levels             
       call rttov_intex_ad (kflevg                         ,      & !in
                         &  coef_rttov % nlevels           ,      & !in
                         &  cld_profiles_ad (i_proma) % p  ,      & !inout AD
                         &  profiles_ad     (i_proma) % p  ,      & !inout AD
                         &  cld_profiles_ad (i_proma) % q  ,      & !inout AD
                         &  profiles_ad     (i_proma) % q  ,      & !inout AD
                         &  cld_profiles_fw (i_proma) % p  ,      & !in
                         &  profiles_fw     (i_proma) % p  ,      & !in
                         &  cld_profiles_fw (i_proma) % q  ,      & !in
                         &  profiles_fw     (i_proma) % q)          !out
			 
       call rttov_intex_ad (kflevg                         ,      & !in
                         &  coef_rttov % nlevels           ,      & !in 
                         &  cld_profiles_ad (i_proma) % p  ,      & !inout AD
                         &  profiles_ad     (i_proma) % p  ,      & !inout AD
                         &  cld_profiles_ad (i_proma) % t  ,      & !inout AD
                         &  profiles_ad     (i_proma) % t  ,      & !inout AD
                         &  cld_profiles_fw (i_proma) % p  ,      & !in
                         &  profiles_fw     (i_proma) % p  ,      & !in
                         &  cld_profiles_fw (i_proma) % t  ,      & !in
                         &  profiles_fw     (i_proma) % t)          !out
			 
       phys_ph_ad  (i_proma,1:kflevg+1) = & 
 &     phys_ph_ad  (i_proma,1:kflevg+1) + cld_profiles_ad (i_proma) % ph   (1:kflevg+1) / 100.0_JPRB	 
       phys_p_ad   (i_proma,1:kflevg)   = &
 &     phys_p_ad   (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % p    (1:kflevg)   / 100.0_JPRB	 
       phys_t_ad   (i_proma,1:kflevg)   = &
 &     phys_t_ad   (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % t    (1:kflevg)  	 
       phys_q_ad   (i_proma,1:kflevg)   = & 
 &     phys_q_ad   (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % q    (1:kflevg) * q_mixratio_to_ppmv	 			 

       cld_profiles_ad (i_proma) % ph   (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % p    (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % t    (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % q    (:) = 0.0_JPRB
       
       phys_rfl_ad (i_proma,1:kflevg)   = phys_rfl_ad (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % rain (1:kflevg)
       phys_sfl_ad (i_proma,1:kflevg)   = phys_sfl_ad (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % sp   (1:kflevg)
       phys_cwc_ad (i_proma,1:kflevg)   = phys_cwc_ad (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % clw  (1:kflevg)
       phys_cic_ad (i_proma,1:kflevg)   = phys_cic_ad (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % ciw  (1:kflevg)
       phys_cc_ad  (i_proma,1:kflevg)   = phys_cc_ad  (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % cc   (1:kflevg)			 
			 
       cld_profiles_ad (i_proma) % rain (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % sp   (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % clw  (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % ciw  (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % cc   (:) = 0.0_JPRB

       phys_t2m_ad  (i_proma) = phys_t2m_ad  (i_proma) + profiles_ad (i_proma) % s2m  % t
       phys_q2m_ad  (i_proma) = phys_q2m_ad  (i_proma) + profiles_ad (i_proma) % s2m  % q * q_mixratio_to_ppmv
       phys_u10_ad  (i_proma) = phys_u10_ad  (i_proma) + profiles_ad (i_proma) % s2m  % u
       phys_v10_ad  (i_proma) = phys_v10_ad  (i_proma) + profiles_ad (i_proma) % s2m  % v
       
       phys_ph_ad   (i_proma,kflevg+1) = phys_ph_ad  (i_proma,kflevg+1) + profiles_ad (i_proma) % s2m  % p / 100.0_JPRB             
        
       phys_lsm_ad  (i_proma) = phys_lsm_ad  (i_proma) - profiles_ad (i_proma) % skin % surftype
       phys_tsfc_ad (i_proma) = phys_tsfc_ad (i_proma) + profiles_ad (i_proma) % skin % t
       
       profiles_ad (i_proma) % s2m  % p = 0.0_JPRB
       profiles_ad (i_proma) % s2m  % q = 0.0_JPRB
       profiles_ad (i_proma) % s2m  % t = 0.0_JPRB
       profiles_ad (i_proma) % s2m  % u = 0.0_JPRB
       profiles_ad (i_proma) % s2m  % v = 0.0_JPRB
       
       profiles_ad (i_proma) % skin % t        = 0.0_JPRB 
       profiles_ad (i_proma) % skin % surftype = 0.0_JPRB
    enddo

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_AD',1,zhook_handle)        
    
    END SUBROUTINE mwave_obsop_rttov_ad
