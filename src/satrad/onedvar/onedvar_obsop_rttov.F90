    subroutine onedvar_obsop_rttov (ksat, &   ! in: satellite index number (like 1,2 etc)
       &  k1d_x              , &   ! in: number of parameters in control vector
       &  k1d_y              , &   ! in: number of channels
       &  k1d_z              , &   ! in: number of extra parameters
       &  nchannels          , &   ! in: number of channels * number of profiles
       &  kflevg             , &   ! in: number of levels
       &  kproma             , &   ! in: number of profiles (should be 1)
       &  p1d_x              , &   ! in: control vector
       &  p1d_x_xt           , &   ! in: extra fields
       &  phys_p_d           , &   ! in: pressure
       &  phys_ph_d          , &   ! in: pressure at i/f
       &  p1d_y              , &   ! out: calculated TBs
       &  p1d_y_clear        , &   ! out: clear sky TBs (for diagnostics)
       &  pcfrac)                  ! out: cloud fraction used in 2-IC (for diags)

!**** Observation operator for interface with RTTOV-7 or 8
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Set up indices for channels, frequencies, polarizations
!     2. Convert mixing ratios / fluxes to hydrometeor densities
!     3. Interpolate T,q-profiles to RTTOV levels
!     4. Call RTTOVSCATT

!     ONEDVAR_OBSOP_RTTOV is called from ONEDVAR_OBSOP (in IFS)

!     Modifications:

!     A. Geer      4-Apr-2006    Add 10m wind to control vector
!     C. O'Dell    25-Oct-2006   Extension to all MW sensors, compatibility with RTTOV 7 and 8.
!     A. Geer      12-Dec-2006   Remove unnecessary call to satur()
!     C. O'Dell    30-Jan-2006   Zenith angle put into extra stuff vector
!     A. Geer      11-Nov-2007   RTTOV9 compatible

!**** MODULES
    use yomlun       , only: nulout, nulerr      

!* KIND     
    use parkind1     , only: jpim, jprb
    use yomhook      , only: lhook, dr_hook
    use yomancs      , only: rmdi

!* IFS
    use onedvar_const, only: fastem_ocean, fastem_land_coeff
    use onedvar_variables, only: coef_rttov, coef_scatt
    
    use rttov_const  , only: errorstatus_success , errorstatus_fatal, &
                           & npolar_return       , npolar_compute, &
                           & q_mixratio_to_ppmv
    use rttov_types  , only: rttov_coef          , &
                           & rttov_scatt_coef    , &
                           & profile_type        , &
                           & profile_cloud_type  , &
                           & radiance_type       , &
                           & transmission_type
  
    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: ksat, k1d_x, k1d_y, k1d_z, kflevg, kproma
    integer (kind=jpim), intent    (in) :: nchannels
    real    (kind=jprb), intent    (in), dimension (kproma,k1d_x)    :: p1d_x
    real    (kind=jprb), intent (inout), dimension (kproma,k1d_z)    :: p1d_x_xt
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1) :: phys_ph_d
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)   :: phys_p_d
    real    (kind=jprb), intent   (out), dimension (kproma,k1d_y)    :: p1d_y   
    real    (kind=jprb), intent   (out), dimension (kproma,k1d_y)    :: p1d_y_clear   
    real    (kind=jprb), intent   (out), dimension (kproma)          :: pcfrac  
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)              :: profiles_d     (kproma)
    type (profile_cloud_type)        :: cld_profiles_d (kproma)
    type (radiance_type)             :: radiance_d             
    type (rttov_coef      ), pointer :: coef_pointer         ! coefficients 
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   ! coefficients 

    real (Kind=jprb), target :: p__p (kflevg,kproma)
    real (Kind=jprb), target :: p__t (kflevg,kproma)
    real (Kind=jprb), target :: p__q (kflevg,kproma)

    real (Kind=jprb), target :: cp__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp__sp   (kflevg,kproma)
   
    real    (kind=jprb) :: emissivity_d  (nchannels)     
    integer (kind=jpim) :: frequencies   (nchannels) 
    integer (kind=jpim) :: channels      (nchannels)
    integer (kind=jpim) :: lprofiles     (nchannels)
    logical             :: calcemiss     (nchannels)

!* OTHER        
    integer (kind=jpim), parameter :: iallocate = 1, ideallocate = 0              
    integer (kind=jpim) :: errorstatus (kproma), erroralloc
    integer (kind=jpim) :: i_y, i_lev, i_proma, i_chan, i_polid, i_btout
    real    (kind=jprb) :: t_2m, q_2m, u_10m, v_10m, ls, p_sfc, t_sfc
    real    (kind=jprb) :: zenangle, latitude
              
! adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_alloc_rad.h"
#include "rttov_intex.h"
#include "rttov_scatt.h"
#include "rttov_scatt_setupindex.h"

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_RTTOV',0,zhook_handle)

!* Set-up
    errorstatus (:) = errorstatus_success
    p1d_y     (:,:) = 0.0_JPRB    
    p1d_y_clear(:,:) = 0.0_JPRB    

    coef_pointer       => coef_rttov (ksat)
    scatt_coef_pointer => coef_scatt (ksat)   

!* Set index arrays
    emissivity_d (1:nchannels) = 0.0_jprb
    calcemiss (1:nchannels)    = emissivity_d (1:nchannels) < 0.01_JPRB

    call rttov_scatt_setupindex ( kproma, &  ! in  
      & k1d_y,       & ! in 
      & coef_pointer,& ! in
      & nchannels,   & ! in
      & channels,    & ! out
      & lprofiles,   & ! out
      & frequencies)   ! out
   
!* Allocate RTTOV/RTTOVSCATT arrays
    do i_proma = 1, kproma

       profiles_d (i_proma) % nlevels = kflevg 
       profiles_d (i_proma) % p   => p__p   (:,i_proma)  
       profiles_d (i_proma) % t   => p__t   (:,i_proma) 
       profiles_d (i_proma) % q   => p__q   (:,i_proma) 

       cld_profiles_d (i_proma) % use_totalice = .false.
       cld_profiles_d (i_proma) % nlevels = kflevg 
       cld_profiles_d (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles_d (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles_d (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles_d (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles_d (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles_d (i_proma) % sp  => cp__sp   (:,i_proma)

    enddo

! Allocate radiance results arrays
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_d, kflevg, iallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('ONEDVAR_OBSOP_RTTOV: memory allocation failed')
    endif 

!* Fill in RTTOV arrays once per profile
    do i_proma = 1, kproma
       t_2m  = p1d_x_xt (i_proma,7*kflevg+1)
       q_2m  = p1d_x_xt (i_proma,7*kflevg+2)
       u_10m = p1d_x    (i_proma,2*kflevg+1)
       v_10m = p1d_x    (i_proma,2*kflevg+2)
       ls    = p1d_x_xt (i_proma,7*kflevg+8)
       p_sfc = p1d_x_xt (i_proma,7*kflevg+9)
       t_sfc = p1d_x_xt (i_proma,7*kflevg+10)
       zenangle = p1d_x_xt (i_proma,7*kflevg+13)
       latitude = p1d_x_xt (i_proma,7*kflevg+14)
       
       profiles_d (i_proma) % p (1:kflevg) = phys_p_d (i_proma, 1:kflevg) / 100.0_JPRB
       profiles_d (i_proma) % t (1:kflevg) = p1d_x    (i_proma, 1:kflevg)  
       profiles_d (i_proma) % q (1:kflevg) = p1d_x    (i_proma, kflevg+1:2*kflevg) * q_mixratio_to_ppmv 

       profiles_d (i_proma) % s2m % p = p_sfc / 100.0_JPRB
       profiles_d (i_proma) % s2m % q = q_2m * q_mixratio_to_ppmv
       profiles_d (i_proma) % s2m % o = 0.0_JPRB     ! Unused
       profiles_d (i_proma) % s2m % t = t_2m  
       profiles_d (i_proma) % s2m % u = u_10m 
       profiles_d (i_proma) % s2m % v = v_10m 
       profiles_d (i_proma) % s2m % wfetc = 0.0_JPRB ! Unused (solar computations only)
       profiles_d (i_proma) % skin % surftype  = int (1.0_JPRB - ls)   
       profiles_d (i_proma) % skin % watertype = 0  ! Ocean water (!inland seas?)  
       profiles_d (i_proma) % skin % t         = t_sfc 
       profiles_d (i_proma) % skin % fastem(:) = fastem_land_coeff (:)
       profiles_d (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_d (i_proma) % cfraction  =   0.0_JPRB  ! default value

       profiles_d (i_proma) % ozone_data = .false. ! warning
       profiles_d (i_proma) % co2_data   = .false.
       profiles_d (i_proma) % n2o_data   = .false.
       profiles_d (i_proma) % co_data    = .false.
       profiles_d (i_proma) % ch4_data   = .false.
       profiles_d (i_proma) % aer_data   = .false.
       profiles_d (i_proma) % cld_data   = .false.
       profiles_d (i_proma) % clw_data   = .false.

       profiles_d (i_proma) % zenangle   = zenangle
       profiles_d (i_proma) % azangle    = RMDI   ! calcemis_mw will run FASTEM-2

       profiles_d (i_proma) % latitude   = latitude
       profiles_d (i_proma) % elevation  = 0.0_JPRB ! over oceans

       profiles_d (i_proma) % addsolar   = .false.
       profiles_d (i_proma) % addrefrac  = .false.

!* RTTOVSCATT specific arrays
       cld_profiles_d (i_proma) % ph   (1:kflevg+1) = phys_ph_d (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_d (i_proma) % rain (1:kflevg)   = p1d_x_xt  (i_proma,2*kflevg+1:3*kflevg)
       cld_profiles_d (i_proma) % sp   (1:kflevg)   = p1d_x_xt  (i_proma,3*kflevg+1:4*kflevg)                                           
       cld_profiles_d (i_proma) % clw  (1:kflevg)   = p1d_x_xt  (i_proma,4*kflevg+1:5*kflevg)
       cld_profiles_d (i_proma) % ciw  (1:kflevg)   = p1d_x_xt  (i_proma,5*kflevg+1:6*kflevg)                                         
       cld_profiles_d (i_proma) % cc   (1:kflevg)   = p1d_x_xt  (i_proma,6*kflevg+1:7*kflevg)
    
    end do    

!* RTTOVSCATT
    call rttov_scatt ( &
      & errorstatus,          & ! out 
      & kflevg,               & ! in
      & nchannels,            & ! in
      & kproma,               & ! in
      & channels,             & ! in
      & frequencies,          & ! in
      & lprofiles,            & ! in
      & profiles_d,           & ! inout  (to invalid clw absorption)
      & cld_profiles_d,       & ! in
      & coef_pointer      ,   & ! in
      & scatt_coef_pointer,   & ! in
      & calcemiss,            & ! in
      & emissivity_d,         & ! inout
      & radiance_d,           & ! inout
      & pcfrac )                ! out (forward model diagnostic only)

    do i_proma = 1, kproma
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'ONEDVAR_OBSOP_RTTOV: rttov_scatt error for profile', i_proma
       endif

       p1d_y (i_proma,1:k1d_y) = radiance_d % bt (1:k1d_y)       
       p1d_y_clear (i_proma,1:k1d_y) = radiance_d % bt_clear (1:k1d_y)  
         
    end do    

! De-allocate radiance results arrays 
    call rttov_alloc_rad ( erroralloc, nchannels, radiance_d, kflevg, ideallocate)
    if ( erroralloc /= errorstatus_success ) then
      call ABOR1('ONEDVAR_OBSOP_RTTOV: memory deallocation failed')
    endif 
    
    if (lhook) call dr_hook ('ONEDVAR_OBSOP_RTTOV',1,zhook_handle)
    END SUBROUTINE onedvar_obsop_rttov
