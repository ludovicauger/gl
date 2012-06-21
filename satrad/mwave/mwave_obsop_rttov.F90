    SUBROUTINE mwave_obsop_rttov (kflevg, kproma, kchannels,        & ! in: levels, profiles, max/ #channels        
                               &  nchannels   , &                     ! in: dimensions
      &  ksat        , &                     ! in: satellite index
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
      &  prad_zen_fw, &                      ! in: satellite zenith angle
                               &  prad_tb_fw)                         ! out: TB's



!**** Observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for channels, frequencies, polarizations
!     2. Set up RTTOV arrays
!     3. Interpolate T,q-profiles to RTTOV levels
!     4. Call RTTOVSCATT

!     MWAVE_OBSOP_RTTOV is called from MWAVE_OBSOP (ifs/mwave)

!     Modifications:
!
!
!     A. Geer      21-Nov-2007   RTTOV9 version
!     25-Apr-2008   Alan Geer   Extension to multiple sensors

!**** MODULES
    use yomlun     , only: nulout, nulerr      

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook,   dr_hook
    use yomancs    , only: RMDI

!* IFS
    use mwave_const, only: zenangle, fastem_ocean, fastem_land_coeff, &
                         & coef_rttov, coef_scatt
    use parmwave,    only: rmissing_angle
    
    use rttov_const, only: errorstatus_success , errorstatus_fatal, &
                         & npolar_return       , npolar_compute, &
                         & q_mixratio_to_ppmv
    use rttov_types, only: rttov_coef          , &
                         & rttov_scatt_coef    , &
                         & profile_type        , &
                         & profile_cloud_type  , &
                         & radiance_type , &
                         & transmission_type
  
    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: kflevg, kproma, kchannels
    integer (kind=jpim), intent    (in) :: nchannels
    integer (kind=jpim), intent    (in) :: ksat 
    
       
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_fw
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_fw   , phys_t_fw  , phys_q_fw  , &
                                                                      &  phys_sfl_fw,  phys_rfl_fw, phys_cwc_fw, &
                                                                      &  phys_cic_fw , phys_cc_fw    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm_fw , &
                                                                      &  phys_tsfc_fw       
    real    (kind=jprb), intent    (in), dimension (kproma)           :: prad_zen_fw   
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tb_fw   
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)              :: profiles_fw     (kproma)
    type (profile_cloud_type)        :: cld_profiles_fw (kproma)
    type (radiance_type)             :: radiance_fw   
              
    type (rttov_coef      ), pointer :: coef_pointer         
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   

    real (Kind=jprb), target :: p__p   (kflevg,kproma)
    real (Kind=jprb), target :: p__t   (kflevg,kproma)
    real (Kind=jprb), target :: p__q   (kflevg,kproma)

    real (Kind=jprb), target :: cp__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp__sp   (kflevg,kproma)
    
    real    (kind=jprb) :: emissivity_fw  (nchannels) 

    integer (kind=jpim) :: frequencies   (nchannels) 
    integer (kind=jpim) :: channels      (nchannels)
    integer (kind=jpim) :: lprofiles     (nchannels)
    logical             :: calcemiss     (nchannels)
    real (Kind=jprb)    :: cfrac         (nchannels)

!* OTHER                      
    integer (kind=jpim) :: errorstatus (kproma), erroralloc
    integer (kind=jpim) :: i_y, i_lev, i_proma, i_chan, i_polid, i_btout
    integer (kind=jpim), parameter :: iallocate = 1, ideallocate = 0              
              
!* Adjustment variables
    real (kind=jprb) :: zhook_handle
    logical :: llmwave_test
    
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_intex.h"
#include "rttov_scatt.h"
#include "rttov_alloc_rad.h"
#include "rttov_scatt_setupindex.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV',0,zhook_handle)

    llmwave_test=.false.

!* Set-up
    errorstatus (:) = errorstatus_success

    coef_pointer       => coef_rttov(ksat)
    scatt_coef_pointer => coef_scatt(ksat)    

!* Set index arrays
    emissivity_fw (1:nchannels) = 0.0_jprb
    calcemiss (1:nchannels)    = emissivity_fw (1:nchannels) < 0.01_JPRB

    call rttov_scatt_setupindex (kproma, kchannels, coef_pointer , &
                        & nchannels, &
                        & channels                       , & 
                        & lprofiles                      , & 
                        & frequencies)       
    
!*  RTTOV/RTTOVSCATT arrays

    do i_proma = 1, kproma
       profiles_fw (i_proma) % nlevels = kflevg 
       profiles_fw (i_proma) % p   => p__p   (:,i_proma)  
       profiles_fw (i_proma) % t   => p__t   (:,i_proma) 
       profiles_fw (i_proma) % q   => p__q   (:,i_proma) 
    enddo

    do i_proma = 1, kproma
       cld_profiles_fw (i_proma) % use_totalice = .false.
       cld_profiles_fw (i_proma) % nlevels = kflevg 
       cld_profiles_fw (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles_fw (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles_fw (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles_fw (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles_fw (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles_fw (i_proma) % sp  => cp__sp   (:,i_proma)
    enddo

! Allocate radiance results arrays
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, iallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('MWAVE_OBSOP_RTTOV: memory allocation failed')
    endif 
       
!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma
!*** Forward Part    
       profiles_fw (i_proma) % p (1:kflevg) = phys_p_fw (i_proma,1:kflevg) / 100.0_JPRB
       profiles_fw (i_proma) % t (1:kflevg) = phys_t_fw (i_proma,1:kflevg)
       profiles_fw (i_proma) % q (1:kflevg) = phys_q_fw (i_proma,1:kflevg) * q_mixratio_to_ppmv

       profiles_fw (i_proma) % s2m % p = phys_ph_fw  (i_proma,kflevg+1) / 100.0_JPRB
       profiles_fw (i_proma) % s2m % q = phys_q2m_fw (i_proma) * q_mixratio_to_ppmv
       profiles_fw (i_proma) % s2m % o = 0.0_JPRB   ! Unused
       profiles_fw (i_proma) % s2m % t = phys_t2m_fw (i_proma) 
       profiles_fw (i_proma) % s2m % u = phys_u10_fw (i_proma) 
       profiles_fw (i_proma) % s2m % v = phys_v10_fw (i_proma)
       profiles_fw (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)
       
       profiles_fw (i_proma) % skin % surftype   = int (1.0_JPRB - phys_lsm_fw (i_proma))   
       profiles_fw (i_proma) % skin % watertype  = 0  ! Ocean water (!inland seas?)  
       profiles_fw (i_proma) % skin % t          = phys_tsfc_fw (i_proma) 
       profiles_fw (i_proma) % skin % fastem (:) = fastem_land_coeff (:)
       profiles_fw (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_fw (i_proma) % cfraction  =   0.0_JPRB  ! default value

       profiles_fw (i_proma) % ozone_data = .false. ! warning
       profiles_fw (i_proma) % co2_data   = .false.
       profiles_fw (i_proma) % n2o_data   = .false.
       profiles_fw (i_proma) % co_data    = .false.
       profiles_fw (i_proma) % ch4_data   = .false.
       profiles_fw (i_proma) % aer_data   = .false.
       profiles_fw (i_proma) % cld_data   = .false.
       profiles_fw (i_proma) % clw_data   = .false.
       if ( prad_zen_fw(i_proma) /= rmissing_angle ) then 
         profiles_fw (i_proma) % zenangle   = prad_zen_fw(i_proma)
       else
         profiles_fw (i_proma) % zenangle   = zenangle ! SSMI,SSMIS,AMSR-E fixed zenith angle
       endif
       profiles_fw (i_proma) % azangle    = RMDI   ! calcemis_mw will run FASTEM-2

       profiles_fw (i_proma) % addsolar   = .false.
       profiles_fw (i_proma) % addrefrac  = .false.

!* Control variable + other fields 
       cld_profiles_fw (i_proma) % ph   (1:kflevg+1) = phys_ph_fw  (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_fw (i_proma) % rain (1:kflevg)   = phys_rfl_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % sp   (1:kflevg)   = phys_sfl_fw (i_proma,1:kflevg)                                          
       cld_profiles_fw (i_proma) % clw  (1:kflevg)   = phys_cwc_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % ciw  (1:kflevg)   = phys_cic_fw (i_proma,1:kflevg)                                        
       cld_profiles_fw (i_proma) % cc   (1:kflevg)   = phys_cc_fw  (i_proma,1:kflevg)
    
    end do    

!* RTTOVSCATT
    call rttov_scatt (errorstatus,          & ! out 
                    & kflevg,               & ! in
                    & nchannels,            & ! in
                    & kproma,               & ! in
                    & channels,             & ! in
                    & frequencies,          & ! in
                    & lprofiles,            & ! in
                    & profiles_fw,          & ! inout  
                    & cld_profiles_fw,      & ! in
                    & coef_pointer      ,   & ! in
                    & scatt_coef_pointer,   & ! in
                    & calcemiss,            & ! in
                    & emissivity_fw,        & ! inout
                    & radiance_fw,          & ! inout 
                    & cfrac )                 ! out (forward model diagnostic only)

    do i_btout = 1, nchannels
       i_proma = lprofiles (i_btout)
       i_chan  = channels  (i_btout)   ! works only for RTTOV-7 coeff. files b/c nchannels=nfrequencies!!!
    
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'MWAVE_OBSOP_RTTOV: rttov_scatt error for BT', i_btout
       endif        
        
       prad_tb_fw (i_proma,i_chan) = radiance_fw % bt (i_btout)       
    end do    
    
    emissivity_fw (1:nchannels) = 0.0_jprb

    ! De-allocate radiance results arrays 
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, ideallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('ONEDVAR_OBSOP_RTTOV: memory deallocation failed')
    endif 
        
    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV',1,zhook_handle)        
    
    END SUBROUTINE mwave_obsop_rttov
