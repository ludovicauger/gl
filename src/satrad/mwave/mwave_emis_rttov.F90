     SUBROUTINE mwave_emis_rttov (kflevg, kproma, kchannels, & ! in: levels, profiles, max/ #channels 
      &  ksat        , &  ! in: satellite index
      &  phys_p_fw   , &  ! in: pressure
      &  phys_ph_fw  , &  ! in: pressure half levels
      &  phys_t_fw   , &  ! in: temperature
      &  phys_q_fw   , &  ! in: spec. humidity
      &  phys_rfl_fw , &  ! in: rain flux 
      &  phys_sfl_fw , &  ! in: snow flux
      &  phys_cwc_fw , &  ! in: cloud water content 
      &  phys_cic_fw , &  ! in: cloud ice content 
      &  phys_cc_fw  , &  ! in: cloud coverage    
      &  phys_t2m_fw , &  ! in: 2m-temperature
      &  phys_q2m_fw , &  ! in: 2m-spec. humdity                            
      &  phys_u10_fw , &  ! in: 10m-u windspeed
      &  phys_v10_fw , &  ! in: 10m-v windspeed
      &  phys_tsfc_fw, &  ! in: skin temperature   
      &  phys_lsm    , &  ! in: land fraction
      &  phys_lat    , &  ! in: latitude (degrees)
      &  phys_elevation, & ! in: elevation (metres)     
      &  prad_zen, &      ! in: satellite zenith angle
      &  prad_emis, &    ! inout: TB's
      &  prad_tb_fw, &    ! out: TB's
      &  prad_tb_clr, &   ! out: clear sky TB's - diagnostic, forward only
      &  pcfrac )         ! out: cloud fraction - diagnostic, forward only

!**** Observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for channels, frequencies, polarizations
!     2. Set up RTTOV arrays
!     4. Call RTTOVSCATT

!     MWAVE_EMIS_RTTOV is called from MWAVE_EMIS (ifs/mwave)

!     Modifications:
!
!
!     A. Geer      21-Nov-2007   RTTOV9 version
!     25-Apr-2008   Alan Geer   Extension to multiple sensors
!     01-Oct-2008   Alan Geer   Final updates for operational version
!     10-Jun-2009   Alan Geer   Output clear sky TBs for diagnostic purposes

!**** MODULES
    use yomlun     , only: nulout, nulerr      

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook,   dr_hook
    use yomancs    , only: RMDI

!* IFS
    use mwave_const, only: fastem_ocean, fastem_land_coeff, &
                         & coef_rttov, coef_scatt
    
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
    integer (kind=jpim), intent    (in) :: ksat 
    
       
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_fw
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_fw   , phys_t_fw  , phys_q_fw  , &
                                                                      &  phys_sfl_fw,  phys_rfl_fw, phys_cwc_fw, &
                                                                      &  phys_cic_fw , phys_cc_fw    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm , &
                                                                      &  phys_tsfc_fw, phys_lat, phys_elevation       
    real    (kind=jprb), intent    (in), dimension (kproma)           :: prad_zen   
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tb_fw, prad_tb_clr 
    real    (kind=jprb), intent   (inout), dimension (kproma,kchannels,10) :: prad_emis   
    real    (kind=jprb), intent   (out), dimension (kproma)           :: pcfrac   
   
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
 
    integer (kind=jpim) :: nchannels
   
    real    (kind=jprb), allocatable :: emissivity_fw(:) 
    integer (kind=jpim), allocatable :: frequencies(:), channels(:), lprofiles(:)
    logical            , allocatable :: calcemiss(:)

!* OTHER    
    integer (kind=jpim), parameter :: iallocate = 1, ideallocate = 0
    integer (kind=jpim) :: errorstatus (kproma), erroralloc
    integer (kind=jpim) :: i_proma, i_chan, i_btout, jj
              
!* Adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_intex.h"
#include "rttov_emis.h"
#include "rttov_alloc_rad.h"
#include "rttov_scatt_setupindex.h"

    if (lhook) call dr_hook ('MWAVE_EMIS_RTTOV',0,zhook_handle)

    coef_pointer       => coef_rttov(ksat)
    scatt_coef_pointer => coef_scatt(ksat)    
   
!*  RTTOV/RTTOVSCATT arrays

    do i_proma = 1, kproma
       profiles_fw (i_proma) % nlevels = kflevg 
       profiles_fw (i_proma) % p   => p__p   (:,i_proma)  
       profiles_fw (i_proma) % t   => p__t   (:,i_proma) 
       profiles_fw (i_proma) % q   => p__q   (:,i_proma) 

       cld_profiles_fw (i_proma) % use_totalice = .false.
       cld_profiles_fw (i_proma) % nlevels = kflevg 
       cld_profiles_fw (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles_fw (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles_fw (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles_fw (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles_fw (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles_fw (i_proma) % sp  => cp__sp   (:,i_proma)
    enddo
       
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
       
       profiles_fw (i_proma) % skin % surftype   = int (1.0_JPRB - phys_lsm (i_proma))   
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
       profiles_fw (i_proma) % zenangle   = prad_zen(i_proma)
       profiles_fw (i_proma) % azangle    = RMDI   ! calcemis_mw will run FASTEM-2

       profiles_fw (i_proma) % latitude   = phys_lat(i_proma)
       profiles_fw (i_proma) % elevation  = phys_elevation(i_proma)/1000.0_JPRB ! km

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

    !* Calculate RTTOV "all channels" dimension and setup index arrays
    nchannels = kproma * kchannels

    allocate( emissivity_fw(nchannels), frequencies(nchannels), channels(nchannels), &
      &       lprofiles    (nchannels), calcemiss  (nchannels) )

    call rttov_scatt_setupindex (kproma, kchannels, coef_pointer , &
      & nchannels, channels, lprofiles, frequencies)       

! Allocate radiance results arrays
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, iallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('MWAVE_EMIS_RTTOV: memory allocation failed')
    endif 

! for emissivity calculation

    radiance_fw % tbobs     (1:nchannels)   = 0.0_JPRB
    radiance_fw % satemiss     (1:nchannels)   = 0.0_JPRB
    radiance_fw % modemiss     (1:nchannels)   = 0.0_JPRB
    radiance_fw % traemiss     (1:nchannels)   = 0.0_JPRB
    radiance_fw % surfemiss    (1:nchannels)   = 0.0_JPRB
     

   do i_btout = 1, nchannels
       i_proma = lprofiles (i_btout)
       i_chan  = channels  (i_btout)   ! works only for RTTOV-7 coeff. files b/c nchannels=nfrequencies!!!
       
       emissivity_fw(i_btout)= prad_emis (i_proma,i_chan, 7)
       radiance_fw % tbobs (i_btout)    =   prad_emis (i_proma,i_chan,1) 
       
   end do    
    
  
   Do jj = 1,nchannels
     calcemiss(jj) = .false.
     If( emissivity_fw(jj)  > 1.5_JPRB ) calcemiss(jj) = .true.
     If( emissivity_fw(jj)  < .01_JPRB ) calcemiss(jj) = .true.
   End Do


!* RTTOVSCATT
    errorstatus (:) = errorstatus_success
    call rttov_emis (errorstatus,          & ! out 
                    & kflevg,               & ! in
                    & nchannels,            & ! in
                    & kproma,               & ! in
                    & channels,             & ! in
                    & frequencies,          & ! in
                    & lprofiles,            & ! in
                    & profiles_fw,          & ! in  
                    & cld_profiles_fw,      & ! in
                    & coef_pointer      ,   & ! in
                    & scatt_coef_pointer,   & ! in
                    & calcemiss,            & ! in
                    & emissivity_fw,        & ! inout
                    & radiance_fw)       ! in (use revised cloud partitioning)

   
    do i_btout = 1, nchannels
       i_proma = lprofiles (i_btout)
       i_chan  = channels  (i_btout)   ! works only for RTTOV-7 coeff. files b/c nchannels=nfrequencies!!!
    
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'MWAVE_EMIS_RTTOV: rttov_emis error for BT2', i_btout
       endif        
        
       prad_tb_fw (i_proma,i_chan) = radiance_fw % bt (i_btout)    
       
       prad_emis (i_proma,i_chan,2) = radiance_fw % satemiss (i_btout) 
       prad_emis (i_proma,i_chan,3) = radiance_fw % modemiss (i_btout) 
       prad_emis (i_proma,i_chan,4) = radiance_fw % traemiss (i_btout) 
       prad_emis (i_proma,i_chan,5) = radiance_fw % surfemiss (i_btout) 
    end do    
		    
    ! De-allocate radiance results arrays 
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, ideallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('MWAVE_EMIS_RTTOV: memory deallocation failed')
    endif 
 
    deallocate( emissivity_fw, frequencies, channels, lprofiles, calcemiss)
       
    if (lhook) call dr_hook ('MWAVE_EMIS_RTTOV',1,zhook_handle)        
    
    END SUBROUTINE mwave_emis_rttov
