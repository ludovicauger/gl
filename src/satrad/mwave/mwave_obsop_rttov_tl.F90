    SUBROUTINE mwave_obsop_rttov_tl (kflevg, kproma, kchannels, & ! in: levels, profiles, max/ #channels        
      &  luse_channel, &  ! in: which channels to do computations for
      &  ksat,         &  ! in: satellite index
      &  phys_p_fw   , &  ! in: pressure
      &  phys_ph_fw  , &  ! in: pressure half levels
      &  phys_t_fw   , &  ! in: temperature
      &  phys_q_fw   , &  ! in: spec. humidity
      &  phys_rain_fw , &  ! in: rain mmr 
      &  phys_snow_fw , &  ! in: snow mmr
      &  phys_crain_fw, &  ! in: rain mmr (convective)
      &  phys_csnow_fw, &  ! in: snow mmr (convective)
      &  phys_cwc_fw , &  ! in: cloud water content 
      &  phys_cic_fw , &  ! in: cloud ice content 
      &  phys_cc_fw  , &  ! in: cloud coverage    
      &  phys_t2m_fw , &  ! in: 2m-temperature
      &  phys_q2m_fw , &  ! in: 2m-spec. humdity                            
      &  phys_u10_fw , &  ! in: 10m-u windspeed
      &  phys_v10_fw , &  ! in: 10m-v windspeed
      &  phys_tsfc_fw, &  ! in: skin temperature  
      &  pcfrac_fw   , &  ! in: cloud fraction 
      &  phys_lsm,     &  ! in: land fraction
      &  phys_lat    , &  ! in: latitude (degrees)
      &  phys_elevation, & ! in: elevation (metres)     
      &  prad_zen    , &  ! in: satellite zenith angle
      &  prad_azi    , &  ! in: satellite azimuth angle
      &  phys_p_tl   , &  ! in: pressure, TL
      &  phys_ph_tl  , &  ! in: pressure half levels, TL
      &  phys_t_tl   , &  ! in: temperature, TL
      &  phys_q_tl   , &  ! in: spec. humidity, TL
      &  phys_rain_tl , &  ! in: rain mmr (large scale), TL 
      &  phys_snow_tl , &  ! in: snow mmr, TL
      &  phys_crain_tl , &  ! in: rain mmr (convective), TL 
      &  phys_csnow_tl , &  ! in: snow mmr, TL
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
      &  prad_tb_fw  , &  ! out: TB's
      &  prad_tb_tl  , &  ! out: TB's, TL, allsky
      &  prad_tb_tl_clr)  ! out: TB's, TL, clear-sky

!**** Tangent-linear of observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 
 
!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for channels, frequencies, polarizations
!     2. Set up RTTOV arrays
!     3. Call RTTOVSCATTTL

!     To save time in the TL and AD, not all channels' increments need 
!     be computed.  There is no point wasting time when the observation 
!     error is very large (essentially, such channels unused in the 
!     minimisation). "luse_channel" specifies which are to be computed.

!     MWAVE_OBSOP_RTTOV_TL is called from MWAVE_OBSOP_TL (ifs/mwave)

!     Modifications:

!     21-Nov-2007   Alan Geer   RTTOV9 version
!     25-Apr-2008   Alan Geer   Extension to multiple sensors
!     06-Jun-2008   Alan Geer   Performance mods and other updates
!     09-Mar-2009   W.Bell      Add azimuth angle for windsat-like sensors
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
    
    use rttov_const, only: errorstatus_success ,   &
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

    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_tl
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_tl   , phys_t_tl  , phys_q_tl  , &
                                                                      &  phys_snow_tl , phys_rain_tl, &
                                                                      &  phys_csnow_tl , phys_crain_tl, phys_cwc_tl, &
                                                                      &  phys_cic_tl , phys_cc_tl    
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_tl , phys_q2m_tl, &
                                                                      &  phys_u10_tl , phys_v10_tl, &
                                                                      &  phys_tsfc_tl       
    real    (kind=jprb), intent (inout), dimension (kproma,kchannels) :: prad_ee_fw 
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tb_fw, prad_tb_tl, prad_tb_tl_clr 
    real    (kind=jprb), intent   (in),  dimension (kproma)           :: pcfrac_fw, pcfrac_tl
!INTF_END

!* RTTOV/RTTOVSCATT   
    type (rttov_options_scatt) :: opts_scatt  
    type (rttov_profile)       :: profiles_fw     (kproma)
    type (rttov_profile_cloud) :: cld_profiles_fw (kproma)
    type (rttov_radiance)      :: radiance_fw
    type (rttov_profile)       :: profiles_tl     (kproma)
    type (rttov_profile_cloud) :: cld_profiles_tl (kproma)
    type (rttov_radiance)      :: radiance_tl
             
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
    real (Kind=jprb), target :: ptl__p   (kflevg,kproma)
    real (Kind=jprb), target :: ptl__t   (kflevg,kproma)
    real (Kind=jprb), target :: ptl__q   (kflevg,kproma)

    real (Kind=jprb), target :: cptl__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cptl__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cptl__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cptl__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cptl__rain (kflevg,kproma)
    real (Kind=jprb), target :: cptl__sp   (kflevg,kproma)

    integer (kind=jpim) :: nchannels, nchannels_max

    real (kind=jprb) :: zunique_zenith(kproma), znext_zenith(kproma)
    logical (kind=jplm), dimension (kproma,kchannels) :: luse
    logical (kind=jplm) :: lcall_rttov

    type (rttov_emissivity), allocatable :: emissivity_fw(:), emissivity_tl(:) 
    integer (kind=jpim), allocatable :: frequencies(:)
    logical            , allocatable :: calcemiss(:)

!* OTHER                      
    integer (kind=jpim), parameter :: iallocate = 1, ideallocate = 0
    integer (kind=jpim) :: errorstatus, erroralloc
    integer (kind=jpim) :: i_proma, i_chan, i_btout, jj
              
!* Adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_scatt_tl.intfb.h"
#include "rttov_alloc_rad.intfb.h"
#include "rttov_scatt_setupindex.intfb.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_TL',0,zhook_handle)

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
       
       profiles_tl (i_proma) % gas_units = gas_unit_specconc
       profiles_tl (i_proma) % nlevels = kflevg 
       profiles_tl (i_proma) % nlayers = kflevg-1
       profiles_tl (i_proma) % p   => ptl__p   (:,i_proma)  
       profiles_tl (i_proma) % t   => ptl__t   (:,i_proma) 
       profiles_tl (i_proma) % q   => ptl__q   (:,i_proma) 

       cld_profiles_tl (i_proma) % use_totalice = .false.
       cld_profiles_tl (i_proma) % mmr_snowrain = .true.
       cld_profiles_tl (i_proma) % nlevels = kflevg 
       cld_profiles_tl (i_proma) % ph  => cptl__ph   (:,i_proma)
       cld_profiles_tl (i_proma) % cc  => cptl__cc   (:,i_proma)
       cld_profiles_tl (i_proma) % clw => cptl__clw  (:,i_proma)
       cld_profiles_tl (i_proma) % ciw => cptl__ciw  (:,i_proma)
       cld_profiles_tl (i_proma) % rain=> cptl__rain (:,i_proma)
       cld_profiles_tl (i_proma) % sp  => cptl__sp   (:,i_proma)
    enddo
       
!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma
!* FW    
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

!* TL    
       profiles_tl (i_proma) % zenangle   = 0.0_JPRB
       profiles_tl (i_proma) % azangle    = 0.0_JPRB
       profiles_tl (i_proma) % latitude   = 0.0_JPRB 
       profiles_tl (i_proma) % longitude  = 0.0_JPRB 
       profiles_tl (i_proma) % elevation  = 0.0_JPRB 
       profiles_tl (i_proma) % sunzenangle = 0.0_JPRB ! unused but must set (rttov9 bug)
       profiles_tl (i_proma) % sunazangle  = 0.0_JPRB ! unused but must set (rttov9 bug)

       profiles_tl (i_proma) % skin % snow_fraction  = 0.0_JPRB
       profiles_tl (i_proma) % skin % soil_moisture  = 0.0_JPRB
       profiles_tl (i_proma) % skin % foam_fraction  = 0.0_JPRB
       profiles_tl (i_proma) % be  = 0.0_JPRB
       profiles_tl (i_proma) % cosbk  = 0.0_JPRB

       profiles_tl (i_proma) % p (1:kflevg) = phys_p_tl (i_proma,1:kflevg) / 100.0_JPRB
       profiles_tl (i_proma) % t (1:kflevg) = phys_t_tl (i_proma,1:kflevg)
       profiles_tl (i_proma) % q (1:kflevg) = phys_q_tl (i_proma,1:kflevg) 
       
       profiles_tl (i_proma) % s2m % p = phys_ph_tl  (i_proma,kflevg+1) / 100.0_JPRB
       profiles_tl (i_proma) % s2m % q = phys_q2m_tl (i_proma) 
       profiles_tl (i_proma) % s2m % o = 0.0_JPRB
       profiles_tl (i_proma) % s2m % t = phys_t2m_tl (i_proma) 
       profiles_tl (i_proma) % s2m % u = phys_u10_tl (i_proma) 
       profiles_tl (i_proma) % s2m % v = phys_v10_tl (i_proma)
       profiles_tl (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)
       
       profiles_tl (i_proma) % skin % surftype   = 0  ! No meaning   

       profiles_tl (i_proma) % skin % watertype  = watertype_ocean_water
       profiles_tl (i_proma) % skin % salinity   = 0.0_JPRB

       profiles_tl (i_proma) % skin % t          = phys_tsfc_tl (i_proma) 
       profiles_tl (i_proma) % skin % fastem (:) = 0.0_JPRB
       profiles_tl (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_tl (i_proma) % cfraction  =   0.0_JPRB  ! default value

!* Control variable + other fields 
       cld_profiles_tl (i_proma) % ph   (1:kflevg+1) = phys_ph_tl  (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_tl (i_proma) % rain (1:kflevg)   = phys_rain_tl (i_proma,1:kflevg) + phys_crain_tl (i_proma,1:kflevg)
       cld_profiles_tl (i_proma) % sp   (1:kflevg)   = phys_snow_tl (i_proma,1:kflevg) + phys_csnow_tl (i_proma,1:kflevg)                                       
       cld_profiles_tl (i_proma) % clw  (1:kflevg)   = phys_cwc_tl (i_proma,1:kflevg)
       cld_profiles_tl (i_proma) % ciw  (1:kflevg)   = phys_cic_tl (i_proma,1:kflevg)                                        
       cld_profiles_tl (i_proma) % cc   (1:kflevg)   = phys_cc_tl  (i_proma,1:kflevg)
       cld_profiles_tl (i_proma) % cfrac             = pcfrac_tl   (i_proma)
    
    end do    

    !* Calculate RTTOV "all channels" dimension and setup index arrays
    nchannels_max = count(luse_channel)

    allocate( emissivity_fw(nchannels_max), emissivity_tl(nchannels_max), & 
      &       frequencies  (nchannels_max), chanprof     (nchannels_max), &
      &       calcemiss    (nchannels_max) )

    prad_tb_fw (:,:) = 0.0_JPRB
    prad_tb_tl (:,:) = 0.0_JPRB
    prad_tb_tl_clr (:,:) = 0.0_JPRB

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

        emissivity_fw (1:nchannels) % emis_in = 0.0_jprb
        emissivity_tl (1:nchannels) % emis_in = 0.0_JPRB

        do i_btout = 1, nchannels
          i_proma = chanprof(i_btout) % prof
          i_chan  = chanprof(i_btout) % chan   ! does not work for RTTOV-8 coeff. files b/c nchannels=nfrequencies!!!

          emissivity_fw(i_btout) % emis_in= prad_ee_fw (i_proma,i_chan)
        end do

        Do jj = 1,nchannels
          calcemiss(jj) = .false.
          If( emissivity_fw(jj) % emis_in  > 1.5_JPRB ) calcemiss(jj) = .true.
          If( emissivity_fw(jj) % emis_in  < .01_JPRB ) calcemiss(jj) = .true.
        End Do

        ! Allocate radiance results arrays
        call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, iallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV_TL: memory allocation failed - direct radiances')
        endif 

        call rttov_alloc_rad ( erroralloc, nchannels, radiance_tl, kflevg, iallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV_TL: memory allocation failed - TL radiances')
        endif

        !* RTTOVSCATT-TL
        errorstatus = errorstatus_success
        opts_scatt%lusercfrac=.true.
         call rttov_scatt_tl (errorstatus,               &! out
                          & opts_scatt,                 &! in
                          & kflevg,                     &! in
                          & chanprof(1:nchannels),      &! in
                          & frequencies(1:nchannels),   &! in
                          & profiles_fw,                &! inout
                          & cld_profiles_fw,            &! in
                          & coef_pointer,               &! in
                          & scatt_coef_pointer,         &! in
                          & calcemiss(1:nchannels),     &! in
                          & emissivity_fw(1:nchannels), &! inout
                          & profiles_tl,                &! in
                          & cld_profiles_tl,            &! in
                          & emissivity_tl(1:nchannels), &! inout
                          & radiance_fw,                &! inout
                          & radiance_tl)                 ! inout

        if (errorstatus == errorstatus_fatal) then
            write (nulerr,*) 'MWAVE_OBSOP_RTTOV_TL: rttov_scatt error '
        endif

        do i_btout = 1, nchannels
          i_proma = chanprof(i_btout) % prof
          i_chan  = chanprof(i_btout) % chan   ! does not work for RTTOV-8 coeff. files b/c nchannels=nfrequencies!!!

          prad_tb_fw (i_proma,i_chan) = radiance_fw % bt (i_btout)
          prad_tb_tl (i_proma,i_chan) = radiance_tl % bt (i_btout)
          prad_tb_tl_clr (i_proma,i_chan) = radiance_tl % bt_clear (i_btout)

        end do

        ! De-allocate radiance results arrays
        call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, ideallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV_TL: memory deallocation failed - direct radiances')
        endif

        call rttov_alloc_rad ( erroralloc, nchannels, radiance_tl, kflevg, ideallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSO_RTTOV_TL: memory deallocation failed - TL radiances')
        endif

      else
        lcall_rttov=.false.
      endif
    enddo

    deallocate( emissivity_fw, emissivity_tl, frequencies, chanprof, &
      & calcemiss)

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV_TL',1,zhook_handle)        
    
    END SUBROUTINE mwave_obsop_rttov_tl
