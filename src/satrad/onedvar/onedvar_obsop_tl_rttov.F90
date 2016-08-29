    subroutine onedvar_obsop_tl_rttov ( &
      &  ksat           , & ! in: satellite index number (like 1,2 etc)
      &  k1d_x          , & ! in: 
      &  k1d_y          , & ! in: number of calculated channels
      &  k1d_z          , & ! in: 
      &  nchannels      , & ! in: number of calculated channels
      &  kflevg         , & ! in: levels
      &  kproma         , & ! in: number of profiles (should be 1)
      &  p1d_x_d        , & ! in: control vector
      &  p1d_x_xt_d     , & ! in: extra fields
      &  phys_p_d       , & ! in: pressure
      &  phys_ph_d      , & ! in: pressure at i/f
      &  p1d_y_d        , &
      &  p1d_x_tl       , & ! in: control vector
      &  p1d_x_xt_tl    , & ! in: extra fields
      &  phys_p_tl      , & ! in: pressure
      &  phys_ph_tl     , & ! in: pressure at i/f
      &  p1d_y_tl)

!**** Observation operator for interface with RTTOV-8
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Set up indices for channels, frequencies, polarizations
!     2. Convert mixing ratios / fluxes to hydrometeor densities
!     3. Interpolate T,q-profiles to RTTOV levels
!     4. Call RTTOVSCATT

!     ONEDVAR_OBSOP_TL_RTTOV is called from ONEDVAR_RAINTB, ONEDVAR_SIMUL

!     Modifications:
!
!     29-Nov-2006 Alan  Geer   - 10m wind in the control vector (should have been
!                              added at 31R1 but this function is used only in optional 
!                              linearity test).
!                              - Allowed TL changes in a number of surface parameters
!                              previously ignored; removed unnecessary call to satur()   
!     25-Oct-2006 Chris O'Dell Consistency with new onedvar_obsop_rttov
!     11-Nov-2007 Alan  Geer   RTTOV9 compatible
!     08-Mar-2011 Niels Bormann RTTOV-10
!     24-Jan-2013 Cristina Lupu RTTOV-11

!**** MODULES
    use yomlun       , only: nulout, nulerr      

!* KIND     
    use parkind1     , only: jpim, jprb
    use yomhook      , only: lhook,   dr_hook
    use yomancs      , only: RMDI

!* IFS
    use onedvar_const, only: fastem_ocean, fastem_land_coeff
    use onedvar_variables, only: coef_rttov, coef_scatt      
    
    use rttov_const  , only: errorstatus_success , errorstatus_fatal, &
                           & npolar_return       , npolar_compute,    &
                           & q_mixratio_to_ppmv
    use rttov_types  , only: rttov_coefs         , &
                           & rttov_options_scatt , &
                           & rttov_emissivity    , &
                           & rttov_scatt_coef    , &
                           & profile_type        , &
                           & profile_cloud_type  , &
                           & radiance_type       , &
                           & transmission_type   , &
                           & rttov_chanprof

    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: ksat, k1d_x, k1d_y, k1d_z, kflevg, kproma
    integer (kind=jpim), intent    (in) :: nchannels
      
    real    (kind=jprb), intent    (in), dimension (kproma,k1d_x)    :: p1d_x_d   , p1d_x_tl
    real    (kind=jprb), intent (inout), dimension (kproma,k1d_z)    :: p1d_x_xt_d, p1d_x_xt_tl
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1) :: phys_ph_d , phys_ph_tl
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)   :: phys_p_d  , phys_p_tl
    real    (kind=jprb), intent   (out), dimension (kproma,k1d_y)    :: p1d_y_d   , p1d_y_tl
   
!* RTTOV/RTTOVSCATT 
    type (rttov_options_scatt)       :: opts_scatt      
    type (profile_type)              :: profiles_d     (kproma), profiles_tl     (kproma)
    type (profile_cloud_type)        :: cld_profiles_d (kproma), cld_profiles_tl (kproma)
    type (radiance_type)             :: radiance_d             , radiance_tl
             
    type (rttov_coefs     ), pointer :: coef_pointer         ! coefficients 
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   ! coefficients 

    real (Kind=jprb), target :: p__p   (kflevg,kproma)
    real (Kind=jprb), target :: p__t   (kflevg,kproma)
    real (Kind=jprb), target :: p__q   (kflevg,kproma)

    real (Kind=jprb), target :: ptl__p   (kflevg,kproma)
    real (Kind=jprb), target :: ptl__t   (kflevg,kproma)
    real (Kind=jprb), target :: ptl__q   (kflevg,kproma)

    real (Kind=jprb), target :: cp__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp__sp   (kflevg,kproma)

    real (Kind=jprb), target :: cptl__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cptl__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cptl__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cptl__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cptl__rain (kflevg,kproma)
    real (Kind=jprb), target :: cptl__sp   (kflevg,kproma)
    
    type (rttov_emissivity) :: emissivity_d  (nchannels) 
    type (rttov_emissivity) :: emissivity_tl (nchannels)  
    integer (kind=jpim) :: frequencies   (nchannels) 
    type(rttov_chanprof):: chanprof      (nchannels)
    logical             :: calcemiss     (nchannels)

!* OTHER      
    integer (kind=jpim), parameter :: iallocate = 1, ideallocate = 0                              
    integer (kind=jpim) :: errorstatus, erroralloc
    integer (kind=jpim) :: i_y, i_lev, i_proma, i_chan, i_polid, i_btout
    
    real    (kind=jprb) :: t_2m_d , q_2m_d , u_10m_d , v_10m_d , ls_d , p_sfc_d , t_sfc_d
    real    (kind=jprb) :: zenangle, latitude
    real    (kind=jprb) :: t_2m_tl, q_2m_tl, u_10m_tl, v_10m_tl, p_sfc_tl, t_sfc_tl
                  
! adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_alloc_rad.intfb.h"
#include "rttov_scatt_tl.intfb.h"
#include "rttov_scatt_setupindex.intfb.h"

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_TL_RTTOV',0,zhook_handle)

!* Set-up
    errorstatus = errorstatus_success
    
    p1d_y_d   (:,:) = 0.0_JPRB    
    p1d_y_tl  (:,:) = 0.0_JPRB    

    coef_pointer       => coef_rttov (ksat)
    scatt_coef_pointer => coef_scatt (ksat)   

!* Set index arrays
    emissivity_d (1:nchannels)%emis_in = 0.0_jprb
    calcemiss (1:nchannels)    = emissivity_d (1:nchannels)%emis_in < 0.01_JPRB

    call rttov_scatt_setupindex ( kproma, &  ! in  
      & k1d_y,       & ! in 
      & coef_pointer % coef,& ! in
      & nchannels,   & ! in
      & chanprof,    & ! out
      & frequencies)   ! out

    emissivity_tl (1:nchannels)%emis_in = 0.0_JPRB
       
!*  Allocate RTTOV/RTTOVSCATT arrays
    do i_proma = 1, kproma

       profiles_d (i_proma) % nlevels = kflevg 
       profiles_d (i_proma) % p   => p__p   (:,i_proma)  
       profiles_d (i_proma) % t   => p__t   (:,i_proma) 
       profiles_d (i_proma) % q   => p__q   (:,i_proma) 

       profiles_tl (i_proma) % nlevels = kflevg 
       profiles_tl (i_proma) % p   => ptl__p   (:,i_proma)  
       profiles_tl (i_proma) % t   => ptl__t   (:,i_proma) 
       profiles_tl (i_proma) % q   => ptl__q   (:,i_proma) 

       cld_profiles_d (i_proma) % use_totalice = .false.
       cld_profiles_d (i_proma) % nlevels = kflevg 
       cld_profiles_d (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles_d (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles_d (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles_d (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles_d (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles_d (i_proma) % sp  => cp__sp   (:,i_proma)

       cld_profiles_tl (i_proma) % use_totalice = .false.
       cld_profiles_tl (i_proma) % nlevels = kflevg 
       cld_profiles_tl (i_proma) % ph  => cptl__ph   (:,i_proma)
       cld_profiles_tl (i_proma) % cc  => cptl__cc   (:,i_proma)
       cld_profiles_tl (i_proma) % clw => cptl__clw  (:,i_proma)
       cld_profiles_tl (i_proma) % ciw => cptl__ciw  (:,i_proma)
       cld_profiles_tl (i_proma) % rain=> cptl__rain (:,i_proma)
       cld_profiles_tl (i_proma) % sp  => cptl__sp   (:,i_proma)

    enddo

! Allocate radiance results arrays
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_d, kflevg, iallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('ONEDVAR_OBSOP_TL_RTTOV: memory allocation failed - direct radiances')
    endif 

    call rttov_alloc_rad ( erroralloc, nchannels, radiance_tl, kflevg, iallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('ONEDVAR_OBSOP_TL_RTTOV: memory allocation failed - TL radiances')
    endif 
       
!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma

       t_2m_d  = p1d_x_xt_d (i_proma,7*kflevg+1)
       q_2m_d  = p1d_x_xt_d (i_proma,7*kflevg+2)
       u_10m_d = p1d_x_d    (i_proma,2*kflevg+1)
       v_10m_d = p1d_x_d    (i_proma,2*kflevg+2)
       ls_d    = p1d_x_xt_d (i_proma,7*kflevg+8)
       p_sfc_d = p1d_x_xt_d (i_proma,7*kflevg+9)
       t_sfc_d = p1d_x_xt_d (i_proma,7*kflevg+10)
       zenangle= p1d_x_xt_d (i_proma,7*kflevg+13)
       latitude= p1d_x_xt_d (i_proma,7*kflevg+14)
       
       t_2m_tl  = p1d_x_xt_tl (i_proma,7*kflevg+1)
       q_2m_tl  = p1d_x_xt_tl (i_proma,7*kflevg+2)
       u_10m_tl = p1d_x_tl    (i_proma,2*kflevg+1)
       v_10m_tl = p1d_x_tl    (i_proma,2*kflevg+2)
       p_sfc_tl = p1d_x_xt_tl (i_proma,7*kflevg+9)
       t_sfc_tl = p1d_x_xt_tl (i_proma,7*kflevg+10)
     
       profiles_d (i_proma) % p (1:kflevg) = phys_p_d (i_proma, 1:kflevg) / 100.0_JPRB
       profiles_d (i_proma) % t (1:kflevg) = p1d_x_d  (i_proma, 1:kflevg)  
       profiles_d (i_proma) % q (1:kflevg) = p1d_x_d  (i_proma, kflevg+1:2*kflevg) &
        & * q_mixratio_to_ppmv 
       profiles_d (i_proma) % s2m % p = p_sfc_d / 100.0_JPRB
       profiles_d (i_proma) % s2m % q = q_2m_d * q_mixratio_to_ppmv
       profiles_d (i_proma) % s2m % o = 0.0_JPRB
       profiles_d (i_proma) % s2m % t = t_2m_d  
       profiles_d (i_proma) % s2m % u = u_10m_d 
       profiles_d (i_proma) % s2m % v = v_10m_d 
       profiles_d (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)
       profiles_d (i_proma) % skin % surftype  = int (1.0_JPRB - ls_d)   
       profiles_d (i_proma) % skin % watertype = 0  ! Ocean water (!inland seas?)  
       profiles_d (i_proma) % skin % t         = t_sfc_d 
       profiles_d (i_proma) % skin % fastem(:) = fastem_land_coeff (:)
       profiles_d (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_d (i_proma) % cfraction  =   0.0_JPRB  ! default value

       profiles_d (i_proma) % zenangle   = zenangle
       profiles_d (i_proma) % azangle    = RMDI   ! calcemis_mw will run FASTEM-2

       profiles_d (i_proma) % latitude   = latitude
       profiles_d (i_proma) % elevation  = 0.0_JPRB

       profiles_tl (i_proma) % p (:) = 0.0_JPRB ! ignore pressure level sensitivity 
       profiles_tl (i_proma) % t (1:kflevg) = p1d_x_tl  (i_proma, 1:kflevg)  
       profiles_tl (i_proma) % q (1:kflevg) = p1d_x_tl  (i_proma, kflevg+1:2*kflevg) &
        & * q_mixratio_to_ppmv 
       profiles_tl (i_proma) % s2m % p = p_sfc_tl / 100.0_JPRB
       profiles_tl (i_proma) % s2m % q = q_2m_tl * q_mixratio_to_ppmv
       profiles_tl (i_proma) % s2m % o = 0.0_JPRB
       profiles_tl (i_proma) % s2m % t = t_2m_tl
       profiles_tl (i_proma) % s2m % u = u_10m_tl
       profiles_tl (i_proma) % s2m % v = v_10m_tl 
       profiles_tl (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)
       profiles_tl (i_proma) % skin % surftype  = 0.0_JPRB   
       profiles_tl (i_proma) % skin % watertype = 0  ! Ocean water (!inland seas?)  
       profiles_tl (i_proma) % skin % t         = t_sfc_tl
       profiles_tl (i_proma) % skin % fastem(:) = 0.0_JPRB
       profiles_tl (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_tl (i_proma) % cfraction  =   0.0_JPRB  ! default value

       profiles_tl (i_proma) % zenangle   = 0.0_JPRB
       profiles_tl (i_proma) % azangle    = RMDI   ! calcemis_mw will run FASTEM-2

       profiles_tl (i_proma) % latitude   = 0.0_JPRB
       profiles_tl (i_proma) % elevation  = 0.0_JPRB

       cld_profiles_d (i_proma) % ph   (1:kflevg+1) = phys_ph_d   (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_d (i_proma) % rain (1:kflevg)   = p1d_x_xt_d  (i_proma,2*kflevg+1:3*kflevg)
       cld_profiles_d (i_proma) % sp   (1:kflevg)   = p1d_x_xt_d  (i_proma,3*kflevg+1:4*kflevg)
       cld_profiles_d (i_proma) % clw  (1:kflevg)   = p1d_x_xt_d  (i_proma,4*kflevg+1:5*kflevg)
       cld_profiles_d (i_proma) % ciw  (1:kflevg)   = p1d_x_xt_d  (i_proma,5*kflevg+1:6*kflevg)
       cld_profiles_d (i_proma) % cc   (1:kflevg)   = p1d_x_xt_d  (i_proma,6*kflevg+1:7*kflevg)

       cld_profiles_tl (i_proma) % ph   (1:kflevg+1) = 0.0_JPRB ! Ignore pressure level sensitivity
       cld_profiles_tl (i_proma) % rain (1:kflevg)   = p1d_x_xt_tl  (i_proma,2*kflevg+1:3*kflevg)
       cld_profiles_tl (i_proma) % sp   (1:kflevg)   = p1d_x_xt_tl  (i_proma,3*kflevg+1:4*kflevg)
       cld_profiles_tl (i_proma) % clw  (1:kflevg)   = p1d_x_xt_tl  (i_proma,4*kflevg+1:5*kflevg)
       cld_profiles_tl (i_proma) % ciw  (1:kflevg)   = p1d_x_xt_tl  (i_proma,5*kflevg+1:6*kflevg)
       cld_profiles_tl (i_proma) % cc   (1:kflevg)   = p1d_x_xt_tl  (i_proma,6*kflevg+1:7*kflevg)
    
    end do    

    !* RTTOVSCATT
    call rttov_scatt_tl (errorstatus,          & ! out 
                       & opts_scatt,           & ! in
                       & kflevg,               & ! in
                       & chanprof,             & ! in
                       & frequencies,          & ! in
                       & profiles_d,           & ! inout  (to invalid clw absorption)
                       & cld_profiles_d,       & ! in
                       & coef_pointer      ,   & ! in
                       & scatt_coef_pointer,   & ! in
                       & calcemiss,            & ! in
                       & emissivity_d,         & ! inout
                       & profiles_tl,          & ! in
                       & cld_profiles_tl,      & ! in
                       & emissivity_tl,        & ! inout
                       & radiance_d,           & ! inout
                       & radiance_tl)            ! inout 

    if (errorstatus == errorstatus_fatal) then
        write (nulerr,*) 'ONEDVAR_OBSOP_TL_RTTOV: rttov_scatt error '
    endif
    do i_proma = 1, kproma

       p1d_y_d  (i_proma,1:k1d_y) = radiance_d  % bt (1:k1d_y)       
       p1d_y_tl (i_proma,1:k1d_y) = radiance_tl % bt (1:k1d_y)    
    end do    

    ! De-allocate radiance results arrays
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_d, kflevg-1, ideallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('ONEDVAR_OBSOP_TL_RTTOV: memory deallocation failed - direct radiances')
    endif 

    call rttov_alloc_rad ( erroralloc, nchannels, radiance_tl, kflevg, ideallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('ONEDVAR_OBSOP_TL_RTTOV: memory deallocation failed - TL radiances')
    endif   
  
    if (lhook) call dr_hook ('ONEDVAR_OBSOP_TL_RTTOV',1,zhook_handle)
    
    END SUBROUTINE onedvar_obsop_tl_rttov
