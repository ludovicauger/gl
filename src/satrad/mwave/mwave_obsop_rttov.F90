    SUBROUTINE mwave_obsop_rttov (kflevg, kproma, kchannels, kchan, & ! in: levels, profiles, max/ #channels        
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
                               &  phys_psfc_fw, &                     ! in: surface pressure
                               &  phys_tsfc_fw, &                     ! in: skin temperature      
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
                                                                      &  phys_sfl_fw,  phys_rfl_fw, phys_cwc_fw, &
                                                                      &  phys_cic_fw , phys_cc_fw    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm_fw , &
                                                                      &  phys_psfc_fw, phys_tsfc_fw       
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tb_fw   
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)              :: profiles_fw     (kproma)
    type (profile_cloud_type)        :: cld_profiles_fw (kproma)
    type (radiance_cloud_type)       :: radiance_fw   
              
    type (rttov_coef      ), pointer :: coef_pointer         
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   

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
    
    real    (kind=jprb) :: emissivity_fw  (nchannels) 

    integer (kind=jpim) :: polarisations (nchannels,3)
    integer (kind=jpim) :: frequencies   (nchannels) 
    integer (kind=jpim) :: channels      (nfrequencies)
    integer (kind=jpim) :: lprofiles     (nfrequencies)
    integer (kind=jpim) :: lsprofiles    (nchannels)
    logical             :: calcemiss     (nchannels)

!* OTHER                      
    integer (kind=jpim) :: errorstatus (kproma)
    integer (kind=jpim) :: i_y, i_lev, i_proma, i_chan, i_polid, i_btout
              
! adjustment variables
    real (kind=jprb) :: zhook_handle
    logical :: llmwave_test
    
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_intex.h"
#include "rttov_scatt.h"
#include "mwave_rttov_ind.h"
#include "rttov_scattad_test.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV',0,zhook_handle)

    llmwave_test=.false.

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
    enddo

    do i_proma = 1, kproma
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

!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma
!*** Forward Part    
       profiles_fw (i_proma) % p   (:) = coef_rttov % ref_prfl_p (:)
       profiles_fw (i_proma) % clw (:) = 0.0_JPRB   
       profiles_fw (i_proma) % o3  (:) = 1.0e-7_JPRB   
       
       profiles_fw (i_proma) % s2m % p = phys_psfc_fw (i_proma) / 100.0_JPRB
       profiles_fw (i_proma) % s2m % q = phys_q2m_fw  (i_proma) * q_mixratio_to_ppmv
       profiles_fw (i_proma) % s2m % o = 0.0_JPRB
       profiles_fw (i_proma) % s2m % t = phys_t2m_fw  (i_proma) 
       profiles_fw (i_proma) % s2m % u = phys_u10_fw  (i_proma) 
       profiles_fw (i_proma) % s2m % v = phys_v10_fw  (i_proma)
       
       profiles_fw (i_proma) % skin % surftype   = int (1.0_JPRB - phys_lsm_fw (i_proma))   
       profiles_fw (i_proma) % skin % t          = phys_tsfc_fw (i_proma) 
       profiles_fw (i_proma) % skin % fastem (:) = fastem_land_coeff (:)

       profiles_fw (i_proma) % ozone_data = .false. ! warning
       profiles_fw (i_proma) % co2_data   = .false.
       profiles_fw (i_proma) % clw_data   = .false.
       profiles_fw (i_proma) % zenangle   = zenangle
       profiles_fw (i_proma) % azangle    = 0.0_JPRB    ! default value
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
    
! Interpolate input (T/q)-profiles to rttov pressure levels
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
    call rttov_scatt (errorstatus,          & ! out 
                    & kflevg,               & ! in
                    & coef_rttov % nlevels, & ! in
                    & nfrequencies,         & ! in
                    & nchannels,            & ! in
                    & nbtout,               & ! in
                    & kproma,               & ! in
                    & polarisations,        & ! in
                    & channels,             & ! in
                    & frequencies,          & ! in
                    & lprofiles,            & ! in
                    & lsprofiles,           & ! in
                    & profiles_fw,          & ! inout  
                    & cld_profiles_fw,      & ! in
                    & coef_pointer      ,   & ! in
                    & scatt_coef_pointer,   & ! in
                    & calcemiss,            & ! in
                    & emissivity_fw,        & ! inout
                    & radiance_fw)            ! inout 

    do i_btout = 1, nbtout
       i_proma = lsprofiles (i_btout)
       i_chan  = channels   (i_btout)   ! works only for RTTOV-7 coeff. files b/c nchannels=nfrequencies!!!
    
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'MWAVE_OBSOP_RTTOV: rttov_scatt error for BT', i_btout
      endif        
        
       prad_tb_fw (i_proma,i_chan) = radiance_fw % bt (i_btout)       
    end do    
    
    emissivity_fw (1:nchannels) = 0.0_jprb
    
    if(llmwave_test)then
      call rttov_scattad_test (kflevg, kproma, &
          & nfrequencies, nchannels, nbtout, coef_pointer, scatt_coef_pointer, &
          & lprofiles                      , & 
          & lsprofiles                     , & 
          & channels                       , & 
          & frequencies                    , & 
          & polarisations                  , & 
          & emissivity_fw                  , &
	      & profiles_fw                    , &
	      & cld_profiles_fw)      
    endif
    
    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV',1,zhook_handle)        
    
    END SUBROUTINE mwave_obsop_rttov
