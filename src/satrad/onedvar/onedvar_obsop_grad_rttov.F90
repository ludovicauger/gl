    subroutine onedvar_obsop_grad_rttov (ksat, k1d_x, k1d_y, k1d_z, &        
                                      &  nfrequencies, nchannels, nbtout , &
                                      &  kflevg, kproma     , &            ! in: levels, profiles
                                      &  p1d_x_d            , &            ! in: control vector
                                      &  p1d_x_xt_d         , &            ! in: extra fields
                                      &  p1d_x              , &            ! inout: control vector AD
                                      &  p1d_x_xt           , &            ! inout: extra fields AD
                                      &  phys_p_d           , &            ! in: pressure
                                      &  phys_ph_d          , &            ! in: pressure at i/f
                                      &  p1d_y              , & 
                                      &  pdj_o)

!**** Adjoint of observation operator for interface with RTTOV-8
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Set up indices for channels, frequencies, polarizations
!     2. Convert mixing ratios/fluxes to hydrometeor densities
!     3. Interpolate T,q-profiles to RTTOV levels
!     4. Call RTTOVSCATT
!     5. Calculate AD of radiances with gradient of cost-function
!     6. Calculate AD of interpolatation between RTTOV and model levels
!     7. Calculate AD of conversion between hydrometeor densities and mixing ratios/fluxes

!     ONEDVAR_OBSOP is called from ONEDVAR_RAINTB, ONEDVAR_SIMUL

!     Modifications:

!     A. Geer      4-Apr-2006    Add 10m wind to control vector 
!     C. O'Dell   25-Oct-2006    Consistency with new onedvar_obsop_rttov
!     A. Geer     12-Dec-2006    Remove unnecessary call to satur()

!**** MODULES
    use yomlun       , only: nulout, nulerr

!* KIND     
    use parkind1     , only: jpim, jprb
    use yomhook      , only: lhook,   dr_hook

!* IFS
    use onedvar_const, only: fastem_ocean, fastem_land_coeff
    use onedvar_variables, only: coef_rttov, coef_scatt      
    
    use rttov_const  , only: errorstatus_success , errorstatus_fatal, &
                           & npolar_return       , npolar_compute
    use rttov_types  , only: rttov_coef          , &
                           & rttov_scatt_coef    , &
                           & profile_type        , &
                           & profile_cloud_type  , &
                           & radiance_cloud_type , &
                           & transmission_type
    use mod_cparam   , only: q_mixratio_to_ppmv
      
    implicit none
         
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent    (in) :: ksat, k1d_x, k1d_y, k1d_z, kflevg, kproma
    integer (kind=jpim), intent    (in) :: nfrequencies, nchannels, nbtout
    real    (kind=jprb), intent    (in), dimension (kproma,k1d_y)    :: pdj_o   
    real    (kind=jprb), intent   (out), dimension (kproma,k1d_y)    :: p1d_y   
    real    (kind=jprb), intent    (in), dimension (kproma,k1d_x)    :: p1d_x_d
    real    (kind=jprb), intent (inout), dimension (kproma,k1d_x)    :: p1d_x
    real    (kind=jprb), intent (inout), dimension (kproma,k1d_z)    :: p1d_x_xt_d
    real    (kind=jprb), intent (inout), dimension (kproma,k1d_z)    :: p1d_x_xt
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1) :: phys_ph_d
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)   :: phys_p_d
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)       :: profiles_d     (kproma), profiles     (kproma)
    type (profile_cloud_type) :: cld_profiles_d (kproma), cld_profiles (kproma)
    type (radiance_cloud_type):: radiance_d        , radiance    
    
    type (rttov_coef      ), pointer :: coef_pointer         ! coefficients 
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   ! coefficients 

    real (Kind=jprb), target :: p__p   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__t   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__q   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__o3  (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__clw (coef_rttov(ksat)%nlevels,kproma)

    real (Kind=jprb), target :: cp__p    (kflevg,kproma)
    real (Kind=jprb), target :: cp__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp__t    (kflevg,kproma)
    real (Kind=jprb), target :: cp__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp__sp   (kflevg,kproma)

    real (Kind=jprb), target :: p_d__p   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p_d__t   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p_d__q   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p_d__o3  (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p_d__clw (coef_rttov(ksat)%nlevels,kproma)

    real (Kind=jprb), target :: cp_d__p    (kflevg,kproma)
    real (Kind=jprb), target :: cp_d__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp_d__t    (kflevg,kproma)
    real (Kind=jprb), target :: cp_d__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp_d__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp_d__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp_d__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp_d__sp   (kflevg,kproma)

    real (Kind=jprb), target :: r__clear_out (nbtout)
    real (Kind=jprb), target :: r__out       (nbtout)
    real (Kind=jprb), target :: r__out_clear (nbtout)
    real (Kind=jprb), target :: r__total_out (nbtout)
    real (Kind=jprb), target :: r__clear     (nchannels)
    real (Kind=jprb), target :: r__cloudy    (nchannels)
    real (Kind=jprb), target :: r__total     (nchannels)
    real (Kind=jprb), target :: r__bt        (nchannels)
    real (Kind=jprb), target :: r__bt_clear  (nchannels)
    real (Kind=jprb), target :: r__upclear   (nchannels)
    real (Kind=jprb), target :: r__dnclear   (nchannels)
    real (Kind=jprb), target :: r__reflclear (nchannels)
    real (Kind=jprb), target :: r__overcast  (kflevg,nchannels)
    real (Kind=jprb), target :: r__downcld   (kflevg,nchannels)

    real (Kind=jprb), target :: r_d__clear_out (nbtout)
    real (Kind=jprb), target :: r_d__out       (nbtout)
    real (Kind=jprb), target :: r_d__out_clear (nbtout)
    real (Kind=jprb), target :: r_d__total_out (nbtout)
    real (Kind=jprb), target :: r_d__clear     (nchannels)
    real (Kind=jprb), target :: r_d__cloudy    (nchannels)
    real (Kind=jprb), target :: r_d__total     (nchannels)
    real (Kind=jprb), target :: r_d__bt        (nchannels)
    real (Kind=jprb), target :: r_d__bt_clear  (nchannels)
    real (Kind=jprb), target :: r_d__upclear   (nchannels)
    real (Kind=jprb), target :: r_d__dnclear   (nchannels)
    real (Kind=jprb), target :: r_d__reflclear (nchannels)
    real (Kind=jprb), target :: r_d__overcast  (kflevg,nchannels)
    real (Kind=jprb), target :: r_d__downcld   (kflevg,nchannels)

    real    (kind=jprb) :: emissivity_d  (nchannels)
    real    (kind=jprb) :: emissivity    (nchannels)
    real    (kind=jprb) :: surfem        (nchannels)     
    integer (kind=jpim) :: polarisations (nchannels,3)
    integer (kind=jpim) :: frequencies   (nchannels)
    integer (kind=jpim) :: channels      (nfrequencies)
    integer (kind=jpim) :: lprofiles     (nfrequencies)
    integer (kind=jpim) :: lsprofiles    (nchannels)
    integer (kind=jpim) :: lsprofiles2   (nbtout)
    logical             :: calcemiss     (nchannels)
    integer (kind=jpim) :: mchan         (kproma)

!* OTHER                      
    integer (kind=jpim) :: errorstatus (kproma)
    integer (kind=jpim) :: i_y, i_lev, i_proma, i_chan, i_polid, i_btout
    real    (kind=jprb) :: t_2m, q_2m, u_10m, v_10m, ls, p_sfc, t_sfc, zenangle
    real    (kind=jprb), dimension (kflevg) :: q_ppmv_d, q_ppmv
            
! adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_intex.h"
#include "rttov_scatt.h"
#include "rttov_intex_ad.h"
#include "rttov_scatt_ad.h"
#include "onedvar_set_rtindex.h"
#include "rttov_onedvar_setupindex.h"

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_GRAD_RTTOV',0,zhook_handle)

!* Set-up
    errorstatus (:) = errorstatus_success
    p1d_y     (:,:) = 0.0_JPRB    

    coef_pointer       => coef_rttov (ksat)
    scatt_coef_pointer => coef_scatt (ksat)   
    
!* Set index arrays
    mchan(1:kproma) = nfrequencies / kproma 
    surfem = 0.0_jprb
    call rttov_setupindex  ( mchan, &  ! in
      & kproma        , &  ! in
      & nfrequencies  , &  ! in
      & nchannels     , &  ! in
      & nbtout        , &  ! in
      & coef_pointer  , &  ! in
      & surfem        , &  ! in
      & lprofiles     , &  ! out
      & channels      , &  ! out
      & polarisations , &  ! out
      & emissivity_d)      ! out

    call rttov_onedvar_setupindex ( kproma, &  ! in  
      & mchan,       &  ! in 
      & coef_pointer,&  ! in
      & nchannels,   &  ! in
      & nbtout,      &  ! in
      & lsprofiles,  &  ! out
      & lsprofiles2, &  ! out
      & frequencies  )  ! out

    calcemiss (1:nchannels) = emissivity_d (1:nchannels) < 0.01_JPRB

!*  RTTOV/RTTOVSCATT arrays
 
    do i_proma = 1, kproma
       profiles (i_proma) % nlevels = coef_pointer% nlevels 
       profiles (i_proma) % p   => p__p   (:,i_proma)
       profiles (i_proma) % t   => p__t   (:,i_proma)
       profiles (i_proma) % q   => p__q   (:,i_proma)
       profiles (i_proma) % o3  => p__o3  (:,i_proma)
       profiles (i_proma) % clw => p__clw (:,i_proma)
    enddo

    do i_proma = 1, kproma
       profiles_d (i_proma) % nlevels =  coef_pointer % nlevels 
       profiles_d (i_proma) % p   => p_d__p   (:,i_proma)
       profiles_d (i_proma) % t   => p_d__t   (:,i_proma)
       profiles_d (i_proma) % q   => p_d__q   (:,i_proma)
       profiles_d (i_proma) % o3  => p_d__o3  (:,i_proma)
       profiles_d (i_proma) % clw => p_d__clw (:,i_proma)
    enddo

    do i_proma = 1, kproma
       cld_profiles  (i_proma) % nlevels = kflevg 
       cld_profiles  (i_proma) % p   => cp__p    (:,i_proma)
       cld_profiles  (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles  (i_proma) % t   => cp__t    (:,i_proma)
       cld_profiles  (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles  (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles  (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles  (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles  (i_proma) % sp  => cp__sp   (:,i_proma)
    enddo
 
    do i_proma = 1, kproma
       cld_profiles_d(i_proma) % nlevels = kflevg 
       cld_profiles_d(i_proma) % p   => cp_d__p    (:,i_proma)
       cld_profiles_d(i_proma) % ph  => cp_d__ph   (:,i_proma)
       cld_profiles_d(i_proma) % t   => cp_d__t    (:,i_proma)
       cld_profiles_d(i_proma) % cc  => cp_d__cc   (:,i_proma)
       cld_profiles_d(i_proma) % clw => cp_d__clw  (:,i_proma)
       cld_profiles_d(i_proma) % ciw => cp_d__ciw  (:,i_proma)
       cld_profiles_d(i_proma) % rain=> cp_d__rain (:,i_proma)
       cld_profiles_d(i_proma) % sp  => cp_d__sp   (:,i_proma)
    enddo

    radiance   % clear_out   => r__clear_out
    radiance   % out         => r__out
    radiance   % out_clear   => r__out_clear
    radiance   % total_out   => r__total_out
    radiance   % clear       => r__clear
    radiance   % cloudy      => r__cloudy
    radiance   % total       => r__total
    radiance   % bt          => r__bt
    radiance   % bt_clear    => r__bt_clear
    radiance   % upclear     => r__upclear
    radiance   % dnclear     => r__dnclear
    radiance   % reflclear   => r__reflclear
    radiance   % overcast    => r__overcast
    radiance   % downcld     => r__downcld

    radiance_d % clear_out   => r_d__clear_out
    radiance_d % out         => r_d__out
    radiance_d % out_clear   => r_d__out_clear
    radiance_d % total_out   => r_d__total_out
    radiance_d % clear       => r_d__clear
    radiance_d % cloudy      => r_d__cloudy
    radiance_d % total       => r_d__total
    radiance_d % bt          => r_d__bt
    radiance_d % bt_clear    => r_d__bt_clear
    radiance_d % upclear     => r_d__upclear
    radiance_d % dnclear     => r_d__dnclear
    radiance_d % reflclear   => r_d__reflclear
    radiance_d % overcast    => r_d__overcast
    radiance_d % downcld     => r_d__downcld

!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    do i_proma = 1, kproma
       t_2m  = p1d_x_xt_d (i_proma,7*kflevg+1)
       q_2m  = p1d_x_xt_d (i_proma,7*kflevg+2)
       u_10m = p1d_x_d    (i_proma,2*kflevg+1)
       v_10m = p1d_x_d    (i_proma,2*kflevg+2)
       ls    = p1d_x_xt_d (i_proma,7*kflevg+8)
       p_sfc = p1d_x_xt_d (i_proma,7*kflevg+9)
       t_sfc = p1d_x_xt_d (i_proma,7*kflevg+10)
       zenangle = p1d_x_xt_d (i_proma,7*kflevg+13)
       
       profiles_d (i_proma) % p   (:) = coef_pointer % ref_prfl_p (:)
       profiles_d (i_proma) % clw (:) = 0.0_JPRB   ! warning
       profiles_d (i_proma) % o3  (:) = 1.0e-7_JPRB    ! warning
       profiles_d (i_proma) % s2m % p = p_sfc / 100.0_JPRB
       profiles_d (i_proma) % s2m % q = q_2m * q_mixratio_to_ppmv
       profiles_d (i_proma) % s2m % o = 0.0_JPRB
       profiles_d (i_proma) % s2m % t = t_2m  
       profiles_d (i_proma) % s2m % u = u_10m 
       profiles_d (i_proma) % s2m % v = v_10m 
       profiles_d (i_proma) % skin % surftype  = int (1.0_JPRB - ls)   
       profiles_d (i_proma) % skin % t         = t_sfc 
       profiles_d (i_proma) % skin % fastem(:) = fastem_land_coeff (:)

       profiles_d (i_proma) % ozone_data = .false. ! warning
       profiles_d (i_proma) % co2_data   = .false.
       profiles_d (i_proma) % clw_data   = .false.
       profiles_d (i_proma) % zenangle   = zenangle
       profiles_d (i_proma) % azangle    =   0.0_JPRB  ! default value
       profiles_d (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_d (i_proma) % cfraction  =   0.0_JPRB  ! default value

!* Control variable + other fields 
       cld_profiles_d (i_proma) % ph   (1:kflevg+1) = phys_ph_d  (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_d (i_proma) % p    (1:kflevg)   = phys_p_d   (i_proma,1:kflevg)   / 100.0_JPRB       
       cld_profiles_d (i_proma) % t    (1:kflevg)   = p1d_x_d    (i_proma,         1:  kflevg)  
       cld_profiles_d (i_proma) % rain (1:kflevg)   = p1d_x_xt_d (i_proma,2*kflevg+1:3*kflevg)
       cld_profiles_d (i_proma) % sp   (1:kflevg)   = p1d_x_xt_d (i_proma,3*kflevg+1:4*kflevg)                                           
       cld_profiles_d (i_proma) % clw  (1:kflevg)   = p1d_x_xt_d (i_proma,4*kflevg+1:5*kflevg)
       cld_profiles_d (i_proma) % ciw  (1:kflevg)   = p1d_x_xt_d (i_proma,5*kflevg+1:6*kflevg)                                         
       cld_profiles_d (i_proma) % cc   (1:kflevg)   = p1d_x_xt_d (i_proma,6*kflevg+1:7*kflevg)

!* Convert kg/kg to ppmv
       q_ppmv_d (1:kflevg) = p1d_x_d (i_proma,kflevg+1:2*kflevg) * q_mixratio_to_ppmv

! Interpolate input profile to rttov pressure levels
       call rttov_intex (kflevg                        , &                        
                      &  coef_pointer%nlevels            , &             
                      &  cld_profiles_d (i_proma) % p, &   
                      &  profiles_d     (i_proma) % p, &   
                      &  p1d_x_d        (i_proma,1:kflevg)     , &    
                      &  profiles_d     (i_proma) % t)
    
       call rttov_intex (kflevg                        , &
                      &  coef_pointer%nlevels            , &
                      &  cld_profiles_d (i_proma) % p, &
                      &  profiles_d     (i_proma) % p, &
                      &  q_ppmv_d       (:)            , &
                      &  profiles_d     (i_proma) % q)
    enddo
    
!* RTTOVSCATT
    call rttov_scatt (errorstatus,          & ! out 
                    & kflevg,               & ! in
                    & coef_pointer % nlevels, & ! in
                    & nfrequencies,         & ! in
                    & nchannels,            & ! in
                    & nbtout,               & ! in
                    & kproma,               & ! in
                    & polarisations,        & ! in
                    & channels,             & ! in
                    & frequencies,          & ! in
                    & lprofiles,            & ! in
                    & lsprofiles,           & ! in
                    & profiles_d,           & ! inout  (to invalid clw absorption)
                    & cld_profiles_d,       & ! in
                    & coef_pointer      ,   & ! in
                    & scatt_coef_pointer,   & ! in
                    & calcemiss,            & ! in
                    & emissivity_d,         & ! inout
                    & radiance_d )            ! inout 

!* ADJOINTS    
!* increments for radiance
    radiance % clear_out (:)   = 0.0_JPRB
    radiance % out       (:)   = 0.0_JPRB
    radiance % out_clear (:)   = 0.0_JPRB
    radiance % total_out (:)   = 0.0_JPRB
    radiance % clear     (:)   = 0.0_JPRB
    radiance % cloudy    (:)   = 0.0_JPRB
    radiance % total     (:)   = 0.0_JPRB
    radiance % bt        (:)   = 0.0_JPRB
    radiance % bt_clear  (:)   = 0.0_JPRB
    radiance % upclear   (:)   = 0.0_JPRB
    radiance % dnclear   (:)   = 0.0_JPRB
    radiance % reflclear (:)   = 0.0_JPRB
    radiance % overcast  (:,:) = 0.0_JPRB
    radiance % downcld   (:,:) = 0.0_JPRB

!* increments for emissivity
    emissivity (:) = 0.0_JPRB  

!* increments for atmospheric variables
    do i_proma = 1, kproma    
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'ONEDVAR_OBSOP_GRAD_RTTOV: rttov_scatt error for profile', kproma
       endif       

       radiance % out  (1:k1d_y) = pdj_o   (i_proma,1:k1d_y)
       p1d_y  (i_proma,1:k1d_y) = radiance_d % out (1:k1d_y)       

       profiles (i_proma) % ozone_Data = .False.  ! no meaning
       profiles (i_proma) % co2_Data   = .False.  ! no meaning
       profiles (i_proma) % clw_Data   = .False.  ! no meaning 
       profiles (i_proma) % zenangle   = -1       ! no meaning
       profiles (i_proma) % azangle    = -1       ! no meaning
       profiles (i_proma) % p   (:)    = 0.0_JPRB ! no tl on pressure levels
       profiles (i_proma) % t   (:)    = 0.0_JPRB  
       profiles (i_proma) % o3  (:)    = 0.0_JPRB 
       profiles (i_proma) % clw (:)    = 0.0_JPRB  
       profiles (i_proma) % q   (:)    = 0.0_JPRB
    
!* increments for surface variables
       profiles (i_proma) % s2m % t = 0.0_JPRB
       profiles (i_proma) % s2m % q = 0.0_JPRB
       profiles (i_proma) % s2m % o = 0.0_JPRB
       profiles (i_proma) % s2m % p = 0.0_JPRB
       profiles (i_proma) % s2m % u = 0.0_JPRB 
       profiles (i_proma) % s2m % v = 0.0_JPRB

!* increments for skin variables
       profiles (i_proma) % skin % surftype  = -1  ! no meaning
       profiles (i_proma) % skin % t         = 0.0_JPRB
       profiles (i_proma) % skin % fastem(:) = 0.0_JPRB

!* increments for cloud variables
       profiles (i_proma) % ctp       = 0.0_JPRB
       profiles (i_proma) % cfraction = 0.0_JPRB
 
!* increments for cloud variables
       cld_profiles (i_proma) % p    (:) = 0.0_JPRB
       cld_profiles (i_proma) % ph   (:) = 0.0_JPRB
       cld_profiles (i_proma) % t    (:) = 0.0_JPRB
       cld_profiles (i_proma) % cc   (:) = 0.0_JPRB
       cld_profiles (i_proma) % clw  (:) = 0.0_JPRB
       cld_profiles (i_proma) % ciw  (:) = 0.0_JPRB
       cld_profiles (i_proma) % rain (:) = 0.0_JPRB
       cld_profiles (i_proma) % sp   (:) = 0.0_JPRB 
    end do 
         
    call rttov_scatt_ad (errorstatus,        & ! out
                      &  kflevg,               & ! in
                      &  coef_pointer % nlevels, & ! in
                      &  nfrequencies,       & ! in
                      &  nchannels,          & ! in
                      &  nbtout,             & ! in
                      &  kproma,             & ! in
                      &  polarisations,      & ! in
                      &  channels,           & ! in
                      &  frequencies,        & ! in
                      &  lprofiles,          & ! in
                      &  lsprofiles,         & ! in
                      &  profiles_d,         & ! in
                      &  cld_profiles_d,     & ! in
                      &  coef_pointer,       & ! in
                      &  scatt_coef_pointer, & ! in
                      &  calcemiss,          & ! in
                      &  emissivity_d,       & ! inout
                      &  profiles,           & ! inout
                      &  cld_profiles,       & ! inout
                      &  emissivity,         & ! inout (emissivity ad)
                      &  radiance_d,         & ! inout
                      &  radiance            ) ! inout

    do i_proma = 1, kproma
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'ONEDVAR_OBSOP_GRAD: rttov_scatt_ad error for profile', kproma
       endif

!* convert (T,q)-input RTTOV profiles to model levels             
       call rttov_intex_ad (kflevg                        ,      & !in
                         &  coef_pointer % nlevels          ,      & !in 
                         &  cld_profiles   (i_proma) % p  ,      & !inout AD
                         &  profiles       (i_proma) % p  ,      & !inout AD
                         &  cld_profiles   (i_proma) % t  ,      & !inout AD
                         &  profiles       (i_proma) % t  ,      & !inout AD
                         &  cld_profiles_d (i_proma) % p  ,      & !in
                         &  profiles_d     (i_proma) % p  ,      & !in
                         &  p1d_x_d        (i_proma,1:kflevg),   & !in
                         &  profiles_d     (i_proma) % t)          !out
      
       q_ppmv (:) = 0.0_JPRB       
    
       call rttov_intex_ad (kflevg                        ,      & !in
                         &  coef_pointer % nlevels          ,      & !in
                         &  cld_profiles   (i_proma) % p  ,      & !inout AD
                         &  profiles       (i_proma) % p  ,      & !inout AD
                         &  q_ppmv         (:)            ,      & !inout AD
                         &  profiles       (i_proma) % q  ,      & !inout AD
                         &  cld_profiles_d (i_proma) % p  ,      & !in
                         &  profiles_d     (i_proma) % p  ,      & !in
                         &  q_ppmv_d       (:)            ,      & !in
                         &  profiles_d     (i_proma) % q)          !out

       p1d_x    (i_proma,         1:  kflevg) = p1d_x    (i_proma,         1:  kflevg) + cld_profiles (i_proma) % t    (1:kflevg)    
       p1d_x    (i_proma,  kflevg+1:2*kflevg) = p1d_x    (i_proma,  kflevg+1:2*kflevg) + q_ppmv (1:kflevg) * q_mixratio_to_ppmv  
       p1d_x    (i_proma,         2*kflevg+1) = p1d_x    (i_proma,         2*kflevg+1) + profiles (i_proma) % s2m % u
       p1d_x    (i_proma,         2*kflevg+2) = p1d_x    (i_proma,         2*kflevg+2) + profiles (i_proma) % s2m % v
       
       p1d_x_xt (i_proma,2*kflevg+1:3*kflevg) = p1d_x_xt (i_proma,2*kflevg+1:3*kflevg) + cld_profiles (i_proma) % rain (1:kflevg)
       p1d_x_xt (i_proma,3*kflevg+1:4*kflevg) = p1d_x_xt (i_proma,3*kflevg+1:4*kflevg) + cld_profiles (i_proma) % sp   (1:kflevg)
       p1d_x_xt (i_proma,4*kflevg+1:5*kflevg) = p1d_x_xt (i_proma,4*kflevg+1:5*kflevg) + cld_profiles (i_proma) % clw  (1:kflevg)
       p1d_x_xt (i_proma,5*kflevg+1:6*kflevg) = p1d_x_xt (i_proma,5*kflevg+1:6*kflevg) + cld_profiles (i_proma) % ciw  (1:kflevg)
       p1d_x_xt (i_proma,6*kflevg+1:7*kflevg) = p1d_x_xt (i_proma,6*kflevg+1:7*kflevg) + cld_profiles (i_proma) % cc   (1:kflevg)

       q_ppmv (:) = 0.0_JPRB             
       cld_profiles (i_proma) % rain (:) = 0.0_JPRB
       cld_profiles (i_proma) % sp   (:) = 0.0_JPRB
       cld_profiles (i_proma) % clw  (:) = 0.0_JPRB
       cld_profiles (i_proma) % ciw  (:) = 0.0_JPRB
       cld_profiles (i_proma) % cc   (:) = 0.0_JPRB
       cld_profiles (i_proma) % t    (:) = 0.0_JPRB
    enddo

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_GRAD_RTTOV',1,zhook_handle)
    END SUBROUTINE onedvar_obsop_grad_rttov
