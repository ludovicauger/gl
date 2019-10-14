    SUBROUTINE mwave_obsop_rttov_ad (kflevg, kproma, kchannels,        & ! in: levels, profiles, max/ #channels        
                                  &  luse_channel, &                     ! in: which channels to do computations for 
                                  &  ksat,                             & ! in: satellite index
                                  &  phys_p_fw   , &                     ! in: pressure
                                  &  phys_ph_fw  , &                     ! in: pressure half levels
                                  &  phys_t_fw   , &                     ! in: temperature
                                  &  phys_q_fw   , &                     ! in: spec. humidity
                                  &  phys_rain_fw , &                    ! in: rain mmr (large scale)
                                  &  phys_snow_fw , &                    ! in: snow mmr
                                  &  phys_crain_fw, &                    ! in: rain mmr (convective)
                                  &  phys_csnow_fw, &                    ! in: snow mmr
                                  &  phys_cwc_fw , &                     ! in: cloud water content 
                                  &  phys_cic_fw , &                     ! in: cloud ice content 
                                  &  phys_cc_fw  , &                     ! in: cloud coverage    
                                  &  phys_t2m_fw , &                     ! in: 2m-temperature
                                  &  phys_q2m_fw , &                     ! in: 2m-spec. humdity                            
                                  &  phys_u10_fw , &                     ! in: 10m-u windspeed
                                  &  phys_v10_fw , &                     ! in: 10m-v windspeed
                                  &  phys_tsfc_fw, &                     ! in: skin temperature  
                                  &  pcfrac_fw   , &                     ! in: cfrac
                                  &  phys_lsm    , &                     ! in: land fraction    
                                  &  phys_lat    , &                     ! in: latitude (degrees)
                                  &  phys_elevation, &                   ! in: elevation (metres)  
                                  &  prad_zen    , &                     ! in: satellite zenith angle
                                  &  prad_azi    , &                     ! in: satellite azimuth angle
                                  &  phys_p_ad   , &                     ! in: pressure, AD
                                  &  phys_ph_ad  , &                     ! in: pressure half levels, AD
                                  &  phys_t_ad   , &                     ! in: temperature, AD
                                  &  phys_q_ad   , &                     ! in: spec. humidity, AD
                                  &  phys_rain_ad , &                    ! in: rain mmr (large-scale), AD 
                                  &  phys_snow_ad , &                    ! in: snow mmr, AD
                                  &  phys_crain_ad, &                    ! in: rain mmr (convective), AD 
                                  &  phys_csnow_ad, &                    ! in: snow mmr, AD
                                  &  phys_cwc_ad , &                     ! in: cloud water content, AD 
                                  &  phys_cic_ad , &                     ! in: cloud ice content, AD 
                                  &  phys_cc_ad  , &                     ! in: cloud coverage, AD    
                                  &  phys_t2m_ad , &                     ! in: 2m-temperature, AD
                                  &  phys_q2m_ad , &                     ! in: 2m-spec. humdity, AD                            
                                  &  phys_u10_ad , &                     ! in: 10m-u windspeed, AD
                                  &  phys_v10_ad , &                     ! in: 10m-v windspeed, AD
                                  &  phys_tsfc_ad, &                     ! in: skin temperature, AD      
                                  &  pcfrac_ad   , &                     ! in: cfrac, AD  
                                  &  prad_ee_fw  , &                     ! in:    
                                  &  prad_tb_fw  , &                     ! out: TB's
                                  &  prad_tb_ad  , &                     ! out: TB's, AD, allsky
                                  &  prad_tb_ad_clr)                     ! out: TB's, AD, clearsky

!**** Adjoint of observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for channels, frequencies, polarizations
!     2. Set up RTTOV arrays
!     3. Call RTTOVSCATTAD

!     To save time in the TL and AD, not all channels' increments need 
!     be computed.  There is no point wasting time when the observation 
!     error is very large (essentially, such channels unused in the 
!     minimisation). "luse_channel" specifies which are to be computed.

!     MWAVE_OBSOP_RTTOV_AD is called from MWAVE_OBSOP_AD (ifs/mwave)

!     Modifications:

!     21-Nov-2007   Alan Geer   RTTOV9 version
!     25-Apr-2008   Alan Geer   Extension to multiple sensors
!     06-Jun-2008   Alan Geer   Performance mods and final updates for operations
!     06-Mar-2009   W. Bell     Add azimuth angle for windsat-like sensors
!     07-Apr-2010   Alan Geer   Cloud / precip fraction consistent with physics 
!     08-Mar-2011   Niels Bormann RTTOV-10
!     13-Dec-2012   Alan Geer   Snow and rain in terms of mass mixing ratio [kg/kg]
!     24-Jan-2013   Cristina Lupu RTTOV-11
!     13-Jan-2015   Alan Geer   Possibility of multiple zenith angles (Windsat, GMI)
!     13-Jan-2015   Alan Geer   Clear-sky TL/AD capability for "clear-in-allsky" channels
!     28-Feb-2017   Cristina Lupu RTTOV 12.1 updates

!**** MODULES
!INTF_OFF
    use yomlun     , only: nulout, nulerr      
    use yomhook    , only: lhook,   dr_hook
    use yomancs    , only: RMDI

!* IFS
    use mwave_const, only: fastem_ocean, fastem_land_coeff, &
                         & coef_rttov, coef_scatt
    
    use mod_cparam, only: default_ocean_salinity

    use rttov_const, only: errorstatus_success , &
                          & errorstatus_fatal,     &
                          & npolar_return,         &
                          & npolar_compute,        &
                          & watertype_ocean_water, &
                          & gas_id_watervapour,    &
                          & mair,                  &
                          & gas_mass,              & 
                          & gas_unit_specconc

    use rttov_types, only: rttov_coefs         , &
                         & rttov_options_scatt , &
                         & rttov_emissivity    , &
                         & rttov_scatt_coef    , &
                         & rttov_profile       , &
                         & rttov_profile_cloud,  &
                         & rttov_radiance ,      &
                         & rttov_transmission,   &
                         & rttov_chanprof
  
!* KIND     
!INTF_ON
    use parkind1   , only: jpim, jprb, jplm

    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: kflevg, kproma, kchannels
    logical            , intent    (in) :: luse_channel(kproma,kchannels)
    integer (kind=jpim), intent    (in) :: ksat 

    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_fw
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_fw   , phys_t_fw  , phys_q_fw  , &
                                                                      &  phys_snow_fw , phys_rain_fw, &
                                                                      &  phys_csnow_fw , phys_crain_fw, phys_cwc_fw, &
                                                                      &  phys_cic_fw , phys_cc_fw    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm, &
                                                                      &  phys_tsfc_fw, phys_lat, phys_elevation
    real    (kind=jprb), intent    (in), dimension (kproma,kchannels) :: prad_zen
    real    (kind=jprb), intent    (in), dimension (kproma)           :: prad_azi

    real    (kind=jprb), intent (inout), dimension (kproma,kflevg+1)  :: phys_ph_ad
    real    (kind=jprb), intent (inout), dimension (kproma,kflevg)    :: phys_p_ad   , phys_t_ad  , phys_q_ad  , &
                                                                      &  phys_snow_ad , phys_rain_ad, &
                                                                      &  phys_csnow_ad , phys_crain_ad, phys_cwc_ad, &
                                                                      &  phys_cic_ad , phys_cc_ad    
    real    (kind=jprb), intent (inout), dimension (kproma)           :: phys_t2m_ad , phys_q2m_ad, &
                                                                      &  phys_u10_ad , phys_v10_ad, &
                                                                      &  phys_tsfc_ad       
    real    (kind=jprb), intent   (in), dimension (kproma)  :: pcfrac_fw
    real    (kind=jprb), intent (inout), dimension (kproma) :: pcfrac_ad
 
    real    (kind=jprb), intent (inout), dimension (kproma,kchannels) :: prad_ee_fw
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tb_fw
    real    (kind=jprb), intent (inout), dimension (kproma,kchannels) :: prad_tb_ad 
    real    (kind=jprb), intent (inout), dimension (kproma,kchannels) :: prad_tb_ad_clr
    integer (kind=jpim) :: gas_units 

!INTF_END
  
!* RTTOV/RTTOVSCATT   
    type (rttov_options_scatt)       :: opts_scatt   
    type (rttov_profile)       :: profiles_fw     (kproma)
    type (rttov_profile_cloud) :: cld_profiles_fw (kproma)
    type (rttov_radiance)      :: radiance_fw
    type (rttov_profile)       :: profiles_ad     (kproma)
    type (rttov_profile_cloud) :: cld_profiles_ad (kproma)
    type (rttov_radiance)      :: radiance_ad
             
    type (rttov_coefs     ), pointer :: coef_pointer         
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   
!* FW

    type (rttov_chanprof), allocatable :: chanprof(:)

    real (Kind=jprb), target :: p__p   (kflevg,kproma)
    real (Kind=jprb), target :: p__t   (kflevg,kproma)
    real (Kind=jprb), target :: p__q   (kflevg,kproma)

    real (Kind=jprb), target :: cp__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp__sp   (kflevg,kproma)

!* TL    
    real (Kind=jprb), target :: pad__p   (kflevg,kproma)
    real (Kind=jprb), target :: pad__t   (kflevg,kproma)
    real (Kind=jprb), target :: pad__q   (kflevg,kproma)

    real (Kind=jprb), target :: cpad__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cpad__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cpad__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cpad__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cpad__rain (kflevg,kproma)
    real (Kind=jprb), target :: cpad__sp   (kflevg,kproma)
   
    integer (kind=jpim) :: nchannels, nchannels_max

    real (kind=jprb) :: zunique_zenith(kproma), znext_zenith(kproma)
    logical (kind=jplm), dimension (kproma,kchannels) :: luse
    logical (kind=jplm) :: lcall_rttov

    type    (rttov_emissivity), allocatable :: emissivity_fw(:), emissivity_ad(:) 
    integer (kind=jpim), allocatable :: frequencies(:)
    logical            , allocatable :: calcemiss(:)

!* OTHER   
    integer (kind=jpim), parameter :: iallocate = 1, ideallocate = 0                            
    integer (kind=jpim) :: errorstatus, erroralloc
    integer (kind=jpim) :: i_proma, i_chan, i_btout, jj
              
!* Adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_alloc_rad.intfb.h"
#include "rttov_scatt_ad.intfb.h"
#include "rttov_scatt_setupindex.intfb.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_AD',0,zhook_handle)
 
    coef_pointer       => coef_rttov(ksat)
    scatt_coef_pointer => coef_scatt(ksat)  

!*  RTTOV/RTTOVSCATT arrays
    do i_proma = 1, kproma
       profiles_fw (i_proma) % gas_units = gas_unit_specconc
       profiles_fw (i_proma) % nlevels = kflevg
       profiles_fw (i_proma) % nlayers = kflevg-1
       profiles_fw (i_proma) % p   => p__p   (:,i_proma)  
       profiles_fw (i_proma) % t   => p__t   (:,i_proma) 
       profiles_fw (i_proma) % q   => p__q   (:,i_proma) 

       cld_profiles_fw (i_proma) % use_totalice = .false.
       cld_profiles_fw (i_proma) % mmr_snowrain = .true.
       cld_profiles_fw (i_proma) % nlevels = kflevg 
       cld_profiles_fw (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles_fw (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles_fw (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles_fw (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles_fw (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles_fw (i_proma) % sp  => cp__sp   (:,i_proma)

       profiles_ad (i_proma) % gas_units = gas_unit_specconc
       profiles_ad (i_proma) % nlevels = kflevg
       profiles_ad (i_proma) % nlayers = kflevg-1
       profiles_ad (i_proma) % p   => pad__p   (:,i_proma)  
       profiles_ad (i_proma) % t   => pad__t   (:,i_proma) 
       profiles_ad (i_proma) % q   => pad__q   (:,i_proma) 

       cld_profiles_ad (i_proma) % use_totalice = .false.
       cld_profiles_ad (i_proma) % mmr_snowrain = .true.
       cld_profiles_ad (i_proma) % nlevels = kflevg 
       cld_profiles_ad (i_proma) % ph  => cpad__ph   (:,i_proma)
       cld_profiles_ad (i_proma) % cc  => cpad__cc   (:,i_proma)
       cld_profiles_ad (i_proma) % clw => cpad__clw  (:,i_proma)
       cld_profiles_ad (i_proma) % ciw => cpad__ciw  (:,i_proma)
       cld_profiles_ad (i_proma) % rain=> cpad__rain (:,i_proma)
       cld_profiles_ad (i_proma) % sp  => cpad__sp   (:,i_proma)
    enddo
           
    do i_proma = 1, kproma    

!* Fill in RTTOV/RTTOVSCATT arrays once per profile
       profiles_fw (i_proma) % p (1:kflevg) = phys_p_fw (i_proma,1:kflevg) / 100.0_JPRB
       profiles_fw (i_proma) % t (1:kflevg) = phys_t_fw (i_proma,1:kflevg)
       profiles_fw (i_proma) % q (1:kflevg) = phys_q_fw (i_proma,1:kflevg) 
       
       profiles_fw (i_proma) % s2m % p = phys_ph_fw  (i_proma,kflevg+1) / 100.0_JPRB
       profiles_fw (i_proma) % s2m % q = phys_q2m_fw (i_proma) 
       profiles_fw (i_proma) % s2m % o = 0.0_JPRB
       profiles_fw (i_proma) % s2m % t = phys_t2m_fw (i_proma) 
       profiles_fw (i_proma) % s2m % u = phys_u10_fw (i_proma) 
       profiles_fw (i_proma) % s2m % v = phys_v10_fw (i_proma)
       profiles_fw (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)
       
       profiles_fw (i_proma) % skin % surftype   = int (1.0_JPRB - phys_lsm (i_proma))   

       profiles_fw (i_proma) % skin % watertype  = watertype_ocean_water   ! Ignore freshwater for now
       profiles_fw (i_proma) % skin % salinity   = default_ocean_salinity

       profiles_fw (i_proma) % skin % t          = phys_tsfc_fw (i_proma) 
       profiles_fw (i_proma) % skin % fastem (:) = fastem_land_coeff (:)
       profiles_fw (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_fw (i_proma) % cfraction  =   0.0_JPRB  ! default value

       profiles_fw (i_proma) % azangle    = prad_azi(i_proma)
       profiles_fw (i_proma) % latitude   = phys_lat(i_proma)
       profiles_fw (i_proma) % longitude  = 0.0_JPRB
       profiles_fw (i_proma) % elevation  = phys_elevation(i_proma)/1000.0_JPRB ! km
       profiles_fw (i_proma) % sunzenangle= rmdi       ! Unused (solar computations only)
       profiles_fw (i_proma) % sunazangle = rmdi       ! Unused (solar computations only)

       profiles_fw (i_proma) % skin % snow_fraction  = 0.0_JPRB
       profiles_fw (i_proma) % skin % soil_moisture  = 0.0_JPRB
       profiles_fw (i_proma) % skin % foam_fraction  = 0.0_JPRB
       profiles_fw (i_proma) % be  = 0.0_JPRB
       profiles_fw (i_proma) % cosbk  = 0.0_JPRB

!* Control variable + other fields 
       cld_profiles_fw (i_proma) % ph   (1:kflevg+1) = phys_ph_fw  (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_fw (i_proma) % rain (1:kflevg)   = phys_rain_fw (i_proma,1:kflevg) + phys_crain_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % sp   (1:kflevg)   = phys_snow_fw (i_proma,1:kflevg) + phys_csnow_fw (i_proma,1:kflevg)                                          
       cld_profiles_fw (i_proma) % clw  (1:kflevg)   = phys_cwc_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % ciw  (1:kflevg)   = phys_cic_fw (i_proma,1:kflevg)                                        
       cld_profiles_fw (i_proma) % cc   (1:kflevg)   = phys_cc_fw  (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % cfrac             = pcfrac_fw   (i_proma)

!* Initialize increments for adjoint
       profiles_ad (i_proma) % zenangle   = 0.0_JPRB ! no meaning
       profiles_ad (i_proma) % azangle    = 0.0_JPRB ! no meaning
       profiles_ad (i_proma) % latitude   = 0.0_JPRB ! no meaning
       profiles_ad (i_proma) % longitude  = 0.0_JPRB ! no meaning
       profiles_ad (i_proma) % elevation  = 0.0_JPRB ! no meaning
       profiles_ad (i_proma) % sunzenangle = 0.0_JPRB ! unused but must set (rttov9 bug)
       profiles_ad (i_proma) % sunazangle  = 0.0_JPRB ! unused but must set (rttov9 bug)

       profiles_ad (i_proma) % skin % snow_fraction  = 0.0_JPRB
       profiles_ad (i_proma) % skin % soil_moisture  = 0.0_JPRB
       profiles_ad (i_proma) % skin % foam_fraction  = 0.0_JPRB
       profiles_ad (i_proma) % be  = 0.0_JPRB
       profiles_ad (i_proma) % cosbk  = 0.0_JPRB
       
       profiles_ad (i_proma) % p   (:)    = 0.0_JPRB 
       profiles_ad (i_proma) % t   (:)    = 0.0_JPRB  
       profiles_ad (i_proma) % q   (:)    = 0.0_JPRB
    
       profiles_ad (i_proma) % s2m % t = 0.0_JPRB
       profiles_ad (i_proma) % s2m % q = 0.0_JPRB
       profiles_ad (i_proma) % s2m % o = 0.0_JPRB
       profiles_ad (i_proma) % s2m % p = 0.0_JPRB
       profiles_ad (i_proma) % s2m % u = 0.0_JPRB 
       profiles_ad (i_proma) % s2m % v = 0.0_JPRB
       profiles_ad (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)

       profiles_ad (i_proma) % skin % surftype   = 0.0_JPRB  ! no meaning 

       profiles_ad (i_proma) % skin % watertype  = 0
       profiles_ad (i_proma) % skin % salinity   = 0.0_JPRB

       profiles_ad (i_proma) % skin % t          = 0.0_JPRB
       profiles_ad (i_proma) % skin % fastem (:) = 0.0_JPRB
       profiles_ad (i_proma) % ctp       = 0.0_JPRB ! not used
       profiles_ad (i_proma) % cfraction = 0.0_JPRB ! not used
 
       cld_profiles_ad (i_proma) % ph   (:) = 0.0_JPRB 
       cld_profiles_ad (i_proma) % cc   (:) = 0.0_JPRB 
       cld_profiles_ad (i_proma) % clw  (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % ciw  (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % rain (:) = 0.0_JPRB
       cld_profiles_ad (i_proma) % sp   (:) = 0.0_JPRB 
       cld_profiles_ad (i_proma) % cfrac    = 0.0_JPRB 

    end do 

    ! Calculate RTTOV "all channels" dimension and setup index arrays
    nchannels_max = count(luse_channel)
    allocate( emissivity_fw(nchannels_max), emissivity_ad(nchannels_max), & 
      &       frequencies  (nchannels_max), chanprof     (nchannels_max), &
      &       calcemiss    (nchannels_max) )

    prad_tb_fw (:,:) = 0.0_JPRB

    ! Call RTTOV once for each unique zenith angle (but currently, only Windsat and GMI have more than one angle)
    zunique_zenith = -1.0_JPRB
    lcall_rttov=.true.
    do while(lcall_rttov)

      ! Find next unique zenith angle
      znext_zenith = 75.0_JPRB ! max safe angle
      do i_proma = 1,kproma
        do i_chan = 1,kchannels
          if(prad_zen(i_proma,i_chan) > zunique_zenith(i_proma) .and. &
           & prad_zen(i_proma,i_chan) < znext_zenith(i_proma)) then
            znext_zenith(i_proma) = prad_zen(i_proma,i_chan)
          endif
        enddo
        zunique_zenith(i_proma) = znext_zenith(i_proma)
        luse(i_proma,:) = (prad_zen(i_proma,:) == zunique_zenith(i_proma)) .and. luse_channel(i_proma,:)
      enddo
      nchannels = count(luse)

      if(nchannels > 0) then

        do i_proma = 1, kproma
          profiles_fw (i_proma) % zenangle = zunique_zenith(i_proma)
        enddo

        call rttov_scatt_setupindex (kproma, kchannels, coef_pointer, &
          & nchannels, chanprof(1:nchannels), frequencies(1:nchannels), luse)

        emissivity_ad (1:nchannels) % emis_in = 0.0_JPRB
        emissivity_ad (1:nchannels) % emis_out = 0.0_JPRB

        do i_btout = 1, nchannels
          i_proma = chanprof(i_btout) % prof
          i_chan  = chanprof(i_btout) % chan   ! does not work for RTTOV-8 coeff. files b/c nchannels=nfrequencies!!!

          emissivity_fw(i_btout) % emis_in = prad_ee_fw (i_proma,i_chan)     

        end do

        Do jj = 1,nchannels
          calcemiss(jj) = .false.
          If( emissivity_fw(jj) % emis_in  > 1.5_JPRB ) calcemiss(jj) = .true.
          If( emissivity_fw(jj) % emis_in < .01_JPRB ) calcemiss(jj) = .true.
        End Do

        ! Allocate radiance results arrays
        call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, iallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV_AD: memory allocation failed - adjoint radiances')
        endif 

        call rttov_alloc_rad ( erroralloc, nchannels, radiance_ad, kflevg, iallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV_AD: memory allocation failed - direct radiances')
        endif 

        radiance_ad % clear     (:)   = 0.0_JPRB
        radiance_ad % cloudy    (:)   = 0.0_JPRB
        radiance_ad % total     (:)   = 0.0_JPRB
        radiance_ad % bt        (:)   = 0.0_JPRB
        radiance_ad % bt_clear  (:)   = 0.0_JPRB
        radiance_ad % overcast  (:,:) = 0.0_JPRB

        do i_btout = 1, nchannels 
          i_proma = chanprof(i_btout) % prof
          i_chan  = chanprof(i_btout) % chan   ! does not work for RTTOV-8 coeff. files b/c nchannels=nfrequencies!!!

          radiance_ad % bt (i_btout) = radiance_ad % bt (i_btout) + prad_tb_ad (i_proma,i_chan) 
          prad_tb_ad (i_proma,i_chan) = 0.0_jprb

          radiance_ad % bt_clear (i_btout) = radiance_ad % bt_clear (i_btout) + prad_tb_ad_clr (i_proma,i_chan) 
          prad_tb_ad_clr (i_proma,i_chan) = 0.0_jprb 

        end do

        ! RTTOVSCATT-AD
        errorstatus = errorstatus_success
        opts_scatt%lusercfrac=.true.
        call rttov_scatt_ad (errorstatus,        &! out
                          & opts_scatt,           &! in
                          & kflevg,             &! in
                          & chanprof(1:nchannels), &! in
                          & frequencies(1:nchannels), &! in
                          & profiles_fw,          &! in
                          & cld_profiles_fw,    &! in
                          & coef_pointer,       &! in
                          & scatt_coef_pointer, &! in
                          & calcemiss(1:nchannels), &! in
                          & emissivity_fw(1:nchannels), &! inout
                          & profiles_ad,        &! in
                          & cld_profiles_ad,    &! in
                          & emissivity_ad(1:nchannels), &! inout
                          & radiance_fw,        &! inout
                          & radiance_ad)           ! inout

        if (errorstatus  == errorstatus_fatal) then
            write (nulerr,*) 'MWAVE_OBSOP_RTTOV_AD: rttov_scatt_ad error '
        endif

        do i_proma = 1, kproma

          phys_ph_ad  (i_proma,1:kflevg+1) = & 
    &     phys_ph_ad  (i_proma,1:kflevg+1) + cld_profiles_ad (i_proma) % ph   (1:kflevg+1) / 100.0_JPRB
          phys_p_ad   (i_proma,1:kflevg)   = &
    &     phys_p_ad   (i_proma,1:kflevg)   + profiles_ad (i_proma) % p (1:kflevg) / 100.0_JPRB
          phys_t_ad   (i_proma,1:kflevg)   = &
    &     phys_t_ad   (i_proma,1:kflevg)   + profiles_ad (i_proma) % t (1:kflevg)
          phys_q_ad   (i_proma,1:kflevg)   = & 
    &     phys_q_ad   (i_proma,1:kflevg)   + profiles_ad (i_proma) % q (1:kflevg) 

          cld_profiles_ad (i_proma) % ph   (:) = 0.0_JPRB
          profiles_ad (i_proma) % p    (:) = 0.0_JPRB
          profiles_ad (i_proma) % t    (:) = 0.0_JPRB
          profiles_ad (i_proma) % q    (:) = 0.0_JPRB

          phys_rain_ad (i_proma,1:kflevg)  = phys_rain_ad (i_proma,1:kflevg)  + cld_profiles_ad (i_proma) % rain (1:kflevg)
          phys_snow_ad (i_proma,1:kflevg)  = phys_snow_ad (i_proma,1:kflevg)  + cld_profiles_ad (i_proma) % sp   (1:kflevg)
          phys_crain_ad (i_proma,1:kflevg) = phys_crain_ad (i_proma,1:kflevg) + cld_profiles_ad (i_proma) % rain (1:kflevg)
          phys_csnow_ad (i_proma,1:kflevg) = phys_csnow_ad (i_proma,1:kflevg) + cld_profiles_ad (i_proma) % sp   (1:kflevg)
          phys_cwc_ad (i_proma,1:kflevg)   = phys_cwc_ad (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % clw  (1:kflevg)
          phys_cic_ad (i_proma,1:kflevg)   = phys_cic_ad (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % ciw  (1:kflevg)
          phys_cc_ad  (i_proma,1:kflevg)   = phys_cc_ad  (i_proma,1:kflevg)   + cld_profiles_ad (i_proma) % cc   (1:kflevg)
          pcfrac_ad   (i_proma)            = pcfrac_ad   (i_proma)            + cld_profiles_ad (i_proma) % cfrac

          cld_profiles_ad (i_proma) % rain (:) = 0.0_JPRB
          cld_profiles_ad (i_proma) % sp   (:) = 0.0_JPRB
          cld_profiles_ad (i_proma) % clw  (:) = 0.0_JPRB
          cld_profiles_ad (i_proma) % ciw  (:) = 0.0_JPRB
          cld_profiles_ad (i_proma) % cc   (:) = 0.0_JPRB
          cld_profiles_ad (i_proma) % cfrac    = 0.0_JPRB

          phys_t2m_ad  (i_proma) = phys_t2m_ad  (i_proma) + profiles_ad (i_proma) % s2m  % t
          phys_q2m_ad  (i_proma) = phys_q2m_ad  (i_proma) + profiles_ad (i_proma) % s2m  % q 
          phys_u10_ad  (i_proma) = phys_u10_ad  (i_proma) + profiles_ad (i_proma) % s2m  % u
          phys_v10_ad  (i_proma) = phys_v10_ad  (i_proma) + profiles_ad (i_proma) % s2m  % v

          phys_ph_ad   (i_proma,kflevg+1) = phys_ph_ad  (i_proma,kflevg+1) + profiles_ad (i_proma) % s2m  % p / 100.0_JPRB

          phys_tsfc_ad (i_proma) = phys_tsfc_ad (i_proma) + profiles_ad (i_proma) % skin % t

          profiles_ad (i_proma) % s2m  % p = 0.0_JPRB
          profiles_ad (i_proma) % s2m  % q = 0.0_JPRB
          profiles_ad (i_proma) % s2m  % t = 0.0_JPRB
          profiles_ad (i_proma) % s2m  % u = 0.0_JPRB
          profiles_ad (i_proma) % s2m  % v = 0.0_JPRB
          profiles_ad (i_proma) % skin % t = 0.0_JPRB

        enddo

        do i_btout = 1, nchannels
          i_proma = chanprof(i_btout) % prof
          i_chan  = chanprof(i_btout) % chan   ! does not work for RTTOV-8 coeff. files b/c nchannels=nfrequencies!!!
          prad_tb_fw (i_proma,i_chan) = radiance_fw % bt (i_btout)       
          prad_ee_fw (i_proma,i_chan) = emissivity_fw (i_btout) % emis_out 

        end do

        ! De-allocate radiance results arrays
        call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, ideallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV_AD: memory deallocation failed - direct radiances')
        endif 

        call rttov_alloc_rad ( erroralloc, nchannels, radiance_ad, kflevg, ideallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV_AD: memory deallocation failed - adjoint radiances')
        endif

      else
        lcall_rttov=.false.
      endif
    enddo

    deallocate( emissivity_fw, emissivity_ad, frequencies, chanprof, &
      &  calcemiss)

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_AD',1,zhook_handle)

    END SUBROUTINE mwave_obsop_rttov_ad
