    SUBROUTINE mwave_obsop_rttov (kflevg, kproma, kchannels, & ! in: levels, profiles, max/ #channels
      &  luse_channel, &  ! in: which channels to do computations for
      &  ksat        , &  ! in: satellite index
      &  kcol        , &  ! in: number of independent columns (1 = normal RTTOV-SCATT; >1 is not compatible with TL/AD)
      &  phys_p_fw   , &  ! in: pressure
      &  phys_ph_fw  , &  ! in: pressure half levels
      &  phys_t_fw   , &  ! in: temperature
      &  phys_q_fw   , &  ! in: spec. humidity
      &  phys_rain_fw , &  ! in: rain mmr 
      &  phys_snow_fw , &  ! in: snow mmr (large scale)
      &  phys_crain_fw, &  ! in: rain mmr 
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
      &  phys_lsm    , &  ! in: land fraction
      &  phys_lat    , &  ! in: latitude (degrees)
      &  phys_elevation, & ! in: elevation (metres)     
      &  prad_zen, &      ! in: satellite zenith angle
      &  prad_azi, &      ! in: satellite azimuth angle
      &  prad_ee_fw,  &    ! in: emissivity
      &  prad_ee_out, &     ! out: rttov emissivity out
      &  prad_tausfc_clr, & ! out: trasmittance from surface clear column
      &  prad_tb_fw, &    ! out: TB's
      &  prad_tb_clr, &   ! out: clear sky TB's - diagnostic, forward only
      &  ptau )           ! out: transmittances on half levels

!**** Observation operator for interface with RTTOV-8
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for channels, frequencies, polarizations
!     2. Set up RTTOV arrays
!     4. Call RTTOVSCATT

!     MWAVE_OBSOP_RTTOV is called from MWAVE_OBSOP (ifs/mwave)

!     Modifications:
!
!
!     A. Geer      21-Nov-2007   RTTOV9 version
!     25-Apr-2008   Alan Geer   Extension to multiple sensors
!     01-Oct-2008   Alan Geer   Final updates for operational version
!     09-Mar-2009   W. Bell     Add azimuth angle for windsat-like sensors
!     10-Jun-2009   Alan Geer   Output clear sky TBs for diagnostic purposes
!     07-Apr-2010   Alan Geer   Cloud / precip fraction consistent with physics 
!     13-Dec-2010   Alan Geer   Return transmittances 
!     08-Mar-2011   Niels Bormann  RTTOV-10
!     13-Dec-2012   Alan Geer   Independent column mode (for trajectories only; normally off)
!     01-Feb-2013   F. Baordo   allow rttov emis out
!     01-May-2013   F. Baordo   take out trasmittance from surface (clear column) from rttov
!     24-Jun-2013   Cristina Lupu RTTOV-11
!     13-Jan-2015   Alan Geer   Possibility of multiple zenith angles (Windsat, GMI)
!     28-Feb-2017   C. Lupu RTTOV 12.1 updates

!**** MODULES
!INTF_OFF
    use yomlun     , only: nulout, nulerr      
    use yomhook    , only: lhook,   dr_hook
    use yomancs    , only: RMDI

!* IFS
    use mwave_const, only: fastem_ocean, fastem_land_coeff, &
                         & coef_rttov, coef_scatt

    use mod_cparam, only: default_ocean_salinity
    
    use rttov_const, only: errorstatus_success,    &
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
    integer (kind=jpim), intent    (in) :: kcol  
       
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1)  :: phys_ph_fw
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)    :: phys_p_fw   , phys_t_fw  , phys_q_fw  , &
      & phys_snow_fw,  phys_rain_fw, phys_cwc_fw, phys_cic_fw , phys_cc_fw, phys_crain_fw, phys_csnow_fw   
    real    (kind=jprb), intent    (in), dimension (kproma)           :: phys_t2m_fw , phys_q2m_fw, &
                                                                      &  phys_u10_fw , phys_v10_fw, phys_lsm , &
                                                                      &  phys_tsfc_fw, phys_lat, phys_elevation       
    real    (kind=jprb), intent    (in), dimension (kproma,kchannels) :: prad_zen
    real    (kind=jprb), intent    (in), dimension (kproma)           :: prad_azi
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tb_fw, prad_tb_clr   
    real    (kind=jprb), intent   (in),  dimension (kproma,kchannels) :: prad_ee_fw 
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_ee_out
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels) :: prad_tausfc_clr
    real    (kind=jprb), intent   (in), dimension (kproma)             :: pcfrac_fw   
    real    (kind=jprb), intent   (out), dimension (kproma,kchannels,kflevg+1) :: ptau 
!INTF_END

!* RTTOV/RTTOVSCATT   
    type (rttov_options_scatt)       :: opts_scatt
    type (rttov_profile)              :: profiles_fw     (kproma)
    type (rttov_profile_cloud)        :: cld_profiles_fw (kproma)
    type (rttov_radiance)             :: radiance_fw   
              
    type (rttov_coefs     ), pointer :: coef_pointer         
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   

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

    integer (kind=jpim) :: nchannels, nchannels_max

    real    (kind=jprb), allocatable :: ztau(:,:) 
    type (rttov_emissivity), allocatable :: emissivity_fw(:) 
    real    (kind=jprb), allocatable :: tausfc(:) 
    integer (kind=jpim), allocatable :: frequencies(:)
    logical            , allocatable :: calcemiss(:)

    real (kind=jprb) :: zunique_zenith(kproma), znext_zenith(kproma)
    logical (kind=jplm), dimension (kproma,kchannels) :: luse
    logical (kind=jplm) :: lcall_rttov

!* OTHER    
    integer (kind=jpim), parameter :: iallocate = 1, ideallocate = 0
    integer (kind=jpim) :: errorstatus, erroralloc
    integer (kind=jpim) :: i_proma, i_chan, i_btout, jj, icol

!* Adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_scatt.intfb.h"
#include "rttov_alloc_rad.intfb.h"
#include "rttov_scatt_setupindex.intfb.h"
#include "rttov_distribute_hydro.intfb.h"

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV',0,zhook_handle)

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
    enddo
       
!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma
 
       profiles_fw (i_proma) % p (1:kflevg) = phys_p_fw (i_proma,1:kflevg) / 100.0_JPRB
       profiles_fw (i_proma) % t (1:kflevg) = phys_t_fw (i_proma,1:kflevg)
       profiles_fw (i_proma) % q (1:kflevg) = phys_q_fw (i_proma,1:kflevg) 

       profiles_fw (i_proma) % s2m % p = phys_ph_fw  (i_proma,kflevg+1) / 100.0_JPRB
       profiles_fw (i_proma) % s2m % q = phys_q2m_fw (i_proma) 
       profiles_fw (i_proma) % s2m % o = 0.0_JPRB   ! Unused
       profiles_fw (i_proma) % s2m % t = phys_t2m_fw (i_proma) 
       profiles_fw (i_proma) % s2m % u = phys_u10_fw (i_proma) 
       profiles_fw (i_proma) % s2m % v = phys_v10_fw (i_proma)
       profiles_fw (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)
       
       profiles_fw (i_proma) % skin % surftype   = int (1.0_JPRB - phys_lsm (i_proma))   

       profiles_fw (i_proma) % skin % watertype  = watertype_ocean_water  ! Ignore freshwater
       profiles_fw (i_proma) % skin % salinity   = default_ocean_salinity

       profiles_fw (i_proma) % skin % t          = phys_tsfc_fw (i_proma) 
       profiles_fw (i_proma) % skin % fastem (:) = fastem_land_coeff (:)
       profiles_fw (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_fw (i_proma) % cfraction  =   0.0_JPRB  ! default value

       profiles_fw (i_proma) % azangle    = prad_azi(i_proma)
       profiles_fw (i_proma) % sunzenangle= rmdi       ! Unused (solar computations only) 
       profiles_fw (i_proma) % sunazangle = rmdi       ! Unused (solar computations only)

       profiles_fw (i_proma) % latitude   = phys_lat(i_proma)
       profiles_fw (i_proma) % longitude  = 0.0_JPRB
       profiles_fw (i_proma) % elevation  = phys_elevation(i_proma)/1000.0_JPRB ! km

       profiles_fw (i_proma) % skin % snow_fraction  = 0.0_JPRB
       profiles_fw (i_proma) % skin % soil_moisture  = 0.0_JPRB
       profiles_fw (i_proma) % skin % foam_fraction  = 0.0_JPRB
       profiles_fw (i_proma) % be  = 0.0_JPRB
       profiles_fw (i_proma) % cosbk  = 0.0_JPRB

       cld_profiles_fw (i_proma) % ph   (1:kflevg+1) = phys_ph_fw  (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_fw (i_proma) % rain (1:kflevg)   = phys_rain_fw (i_proma,1:kflevg) + phys_crain_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % sp   (1:kflevg)   = phys_snow_fw (i_proma,1:kflevg) + phys_csnow_fw (i_proma,1:kflevg)                                        
       cld_profiles_fw (i_proma) % clw  (1:kflevg)   = phys_cwc_fw (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % ciw  (1:kflevg)   = phys_cic_fw (i_proma,1:kflevg)                                        
       cld_profiles_fw (i_proma) % cc   (1:kflevg)   = phys_cc_fw  (i_proma,1:kflevg)
       cld_profiles_fw (i_proma) % cfrac             = pcfrac_fw   (i_proma)
    
    end do    

    !* Calculate RTTOV "all channels" dimension and setup index arrays
    nchannels_max = count(luse_channel)

    allocate( emissivity_fw(nchannels_max), frequencies(nchannels_max), calcemiss  (nchannels_max), &
              chanprof(nchannels_max), tausfc(nchannels_max) )

    prad_tb_fw      (:,:) = 0.0_JPRB
    prad_ee_out     (:,:) = 0.0_JPRB
    prad_tausfc_clr (:,:) = 0.0_JPRB
    ptau(:,:,:) = 0.0_JPRB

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
        luse(i_proma,:) = prad_zen(i_proma,:) == zunique_zenith(i_proma) .and. luse_channel(i_proma,:)
      enddo
      nchannels = count(luse)

      if(nchannels > 0) then

        do i_proma = 1, kproma
          profiles_fw (i_proma) % zenangle = zunique_zenith(i_proma)
        enddo

        call rttov_scatt_setupindex (kproma, kchannels, coef_pointer, &
          & nchannels, chanprof(1:nchannels), frequencies(1:nchannels), lchannel_subset=luse)

        ! Emissivity
        do i_btout = 1, nchannels
          i_proma = chanprof(i_btout) % prof
          i_chan  = chanprof(i_btout) % chan   ! does not work for RTTOV-8 coeff. files b/c nchannels=nfrequencies!!!

          emissivity_fw(i_btout) % emis_in  = prad_ee_fw (i_proma,i_chan)
          emissivity_fw(i_btout) % emis_out = rmdi
          tausfc(i_btout)         = rmdi
        end do

        Do jj = 1,nchannels
          calcemiss(jj) = .false.
          If( emissivity_fw(jj) % emis_in  > 1.5_JPRB ) calcemiss(jj) = .true.
          If( emissivity_fw(jj) % emis_in  < .01_JPRB ) calcemiss(jj) = .true.
        End Do

        ! Allocate radiance results arrays
        call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, iallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('MWAVE_OBSOP_RTTOV: memory allocation failed')
        endif 
        allocate( ztau(nchannels,kflevg+1) )

        do icol = 1, kcol

          if (kcol > 1) then
            do i_proma = 1, kproma

              ! Overwrite hydro profiles to simulate multiple independent columns
              call rttov_distribute_hydro(kcol, icol, kflevg, phys_cwc_fw(i_proma,:), &
                & phys_cic_fw(i_proma,:), phys_cc_fw(i_proma,:), &
                & phys_rain_fw(i_proma,:), phys_snow_fw(i_proma,:), phys_crain_fw(i_proma,:), phys_csnow_fw(i_proma,:), &
                & 0.05_JPRB, cld_profiles_fw(i_proma)) ! AJGDB 0.05

            enddo
          endif 

          errorstatus = errorstatus_success
          opts_scatt%lusercfrac=.true.
          call rttov_scatt (errorstatus,      & ! out
                      & opts_scatt,           & ! in
                      & kflevg,               & ! in
                      & chanprof(1:nchannels),& ! in
                      & frequencies(1:nchannels), & ! in
                      & profiles_fw,          & ! in  
                      & cld_profiles_fw,      & ! in
                      & coef_pointer      ,   & ! in
                      & scatt_coef_pointer,   & ! in
                      & calcemiss(1:nchannels), & ! in
                      & emissivity_fw(1:nchannels), & ! inout
                      & radiance_fw,          & ! inout 
                      & ptau = ztau,          & ! out, optional
                      & tausfc_clr = tausfc(1:nchannels)) ! out optional transmittance from surface Clear Column

          if (errorstatus == errorstatus_fatal) then
            write (nulerr,*) 'MWAVE_OBSOP_RTTOV: rttov_scatt error'
          endif

          do i_btout = 1, nchannels
            i_proma = chanprof(i_btout) % prof
            i_chan  = chanprof(i_btout) % chan   ! does not work for RTTOV-8 coeff. files b/c nchannels=nfrequencies!!!

            prad_tb_fw  (i_proma,i_chan) = prad_tb_fw  (i_proma,i_chan) + radiance_fw % bt (i_btout)    
            prad_tb_clr (i_proma,i_chan) = radiance_fw % bt_clear (i_btout)  ! The same for all independent columns        
            prad_ee_out (i_proma,i_chan) = prad_ee_out (i_proma,i_chan) + emissivity_fw(i_btout) % emis_out
            prad_tausfc_clr (i_proma,i_chan) = prad_tausfc_clr (i_proma,i_chan) + tausfc(i_btout)       

            ! Pass out transmittances and average
            ptau(i_proma,i_chan,:) = ptau(i_proma,i_chan,:) + ztau(i_btout,:)

          enddo
        end do

        ! Average over any multiple independent columns
        do i_btout = 1, nchannels
          i_proma = chanprof(i_btout) % prof
          i_chan  = chanprof(i_btout) % chan 
          prad_tb_fw(i_proma,i_chan)  = prad_tb_fw(i_proma,i_chan) / kcol
          prad_ee_out(i_proma,i_chan) = prad_ee_out(i_proma,i_chan) / kcol
          prad_tausfc_clr(i_proma,i_chan) = prad_tausfc_clr(i_proma,i_chan) / kcol
          ptau(i_proma,i_chan,:) =  ptau(i_proma,i_chan,:) / kcol
        enddo

        ! De-allocate radiance results arrays
        call rttov_alloc_rad ( erroralloc, nchannels, radiance_fw, kflevg, ideallocate)
        if ( erroralloc /= errorstatus_success ) then
          call ABOR1('ONEDVAR_OBSOP_RTTOV: memory deallocation failed')
        endif
        deallocate(ztau)

      else
        lcall_rttov=.false.
      endif
    enddo

    deallocate( emissivity_fw, frequencies, calcemiss, chanprof, tausfc)

    if (lhook) call dr_hook ('MWAVE_OBSOP_RTTOV',1,zhook_handle)        

    END SUBROUTINE mwave_obsop_rttov
