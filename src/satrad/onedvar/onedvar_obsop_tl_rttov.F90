    subroutine onedvar_obsop_tl_rttov ( &
      &  ksat           , & ! in: satellite index number (like 1,2 etc)
      &  k1d_x          , & ! in: 
      &  k1d_y          , & ! in: number of calculated channels
      &  k1d_z          , & ! in: 
      &  nfrequencies   , & ! in: number of calculated frequencies
      &  nchannels      , & ! in: number of calculated channels
      &  nbtout         , & ! in: number of required output channels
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
!     29-Nov-2006 Alan Geer   - 10m wind in the control vector (should have been
!                             added at 31R1 but this function is used only in optional 
!                             linearity test).
!                             - Allowed TL changes in a number of surface parameters
!                             previously ignored; removed unnecessary call to satur()   
!     25-Oct-2006       C. O'Dell  Consistency with new onedvar_obsop_rttov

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
      
    real    (kind=jprb), intent    (in), dimension (kproma,k1d_x)    :: p1d_x_d   , p1d_x_tl
    real    (kind=jprb), intent (inout), dimension (kproma,k1d_z)    :: p1d_x_xt_d, p1d_x_xt_tl
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg+1) :: phys_ph_d , phys_ph_tl
    real    (kind=jprb), intent    (in), dimension (kproma,kflevg)   :: phys_p_d  , phys_p_tl
    real    (kind=jprb), intent   (out), dimension (kproma,k1d_y)    :: p1d_y_d   , p1d_y_tl
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)              :: profiles_d     (kproma), profiles_tl     (kproma)
    type (profile_cloud_type)        :: cld_profiles_d (kproma), cld_profiles_tl (kproma)
    type (radiance_cloud_type)       :: radiance_d             , radiance_tl
             
    type (rttov_coef      ), pointer :: coef_pointer         ! coefficients 
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   ! coefficients 

    real (Kind=jprb), target :: p__p   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__t   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__q   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__o3  (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: p__clw (coef_rttov(ksat)%nlevels,kproma)

    real (Kind=jprb), target :: ptl__p   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: ptl__t   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: ptl__q   (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: ptl__o3  (coef_rttov(ksat)%nlevels,kproma)
    real (Kind=jprb), target :: ptl__clw (coef_rttov(ksat)%nlevels,kproma)

    real (Kind=jprb), target :: cp__p    (kflevg,kproma)
    real (Kind=jprb), target :: cp__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cp__t    (kflevg,kproma)
    real (Kind=jprb), target :: cp__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cp__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cp__rain (kflevg,kproma)
    real (Kind=jprb), target :: cp__sp   (kflevg,kproma)

    real (Kind=jprb), target :: cptl__p    (kflevg,kproma)
    real (Kind=jprb), target :: cptl__ph   (kflevg+1,kproma)
    real (Kind=jprb), target :: cptl__t    (kflevg,kproma)
    real (Kind=jprb), target :: cptl__cc   (kflevg,kproma)
    real (Kind=jprb), target :: cptl__clw  (kflevg,kproma)
    real (Kind=jprb), target :: cptl__ciw  (kflevg,kproma)
    real (Kind=jprb), target :: cptl__rain (kflevg,kproma)
    real (Kind=jprb), target :: cptl__sp   (kflevg,kproma)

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
    
    real (Kind=jprb), target :: rtl__clear_out  (nbtout)
    real (Kind=jprb), target :: rtl__out        (nbtout)
    real (Kind=jprb), target :: rtl__out_clear  (nbtout)
    real (Kind=jprb), target :: rtl__total_out  (nbtout)
    real (Kind=jprb), target :: rtl__clear      (nchannels)
    real (Kind=jprb), target :: rtl__cloudy     (nchannels)
    real (Kind=jprb), target :: rtl__total      (nchannels)
    real (Kind=jprb), target :: rtl__bt         (nchannels)
    real (Kind=jprb), target :: rtl__bt_clear   (nchannels)
    real (Kind=jprb), target :: rtl__upclear    (nchannels)
    real (Kind=jprb), target :: rtl__dnclear    (nchannels)
    real (Kind=jprb), target :: rtl__reflclear  (nchannels)
    real (Kind=jprb), target :: rtl__overcast   (kflevg,nchannels)
    real (Kind=jprb), target :: rtl__downcld    (kflevg,nchannels)
    
    real    (kind=jprb) :: emissivity_d  (nchannels) 
    real    (kind=jprb) :: emissivity_tl (nchannels) 
    real    (kind=jprb) :: surfem        (nchannels)     
    integer (kind=jpim) :: polarisations (nchannels,3)
    integer (kind=jpim) :: frequencies   (nchannels) 
    integer (kind=jpim) :: channels      (nfrequencies)
    integer (kind=jpim) :: lprofiles     (nfrequencies)
    integer (kind=jpim) :: mchan         (kproma)
    integer (kind=jpim) :: lsprofiles    (nchannels)
    integer (kind=jpim) :: lsprofiles2   (nbtout)
    logical             :: calcemiss     (nchannels)

!* OTHER                      
    integer (kind=jpim) :: errorstatus (kproma)
    integer (kind=jpim) :: i_y, i_lev, i_proma, i_chan, i_polid, i_btout
    
    real    (kind=jprb) :: t_2m_d , q_2m_d , u_10m_d , v_10m_d , ls_d , p_sfc_d , t_sfc_d, zenangle
    real    (kind=jprb) :: t_2m_tl, q_2m_tl, u_10m_tl, v_10m_tl, p_sfc_tl, t_sfc_tl
    real    (kind=jprb), dimension (kflevg) :: q_ppmv_d, q_ppmv_tl
                  
! adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_intex.h"
#include "rttov_intex_tl.h"
#include "rttov_scatt_tl.h"
#include "rttov_setupindex.h"
#include "rttov_onedvar_setupindex.h"

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_TL_RTTOV',0,zhook_handle)

!* Set-up
    errorstatus (:) = errorstatus_success
    
    p1d_y_d   (:,:) = 0.0_JPRB    
    p1d_y_tl  (:,:) = 0.0_JPRB    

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
    emissivity_tl (1:nchannels) = 0.0_JPRB
    
    
!*  RTTOV/RTTOVSCATT arrays

    do i_proma = 1, kproma
       profiles_d (i_proma) % nlevels = coef_pointer % nlevels 
       profiles_d (i_proma) % p   => p__p   (:,i_proma)  
       profiles_d (i_proma) % t   => p__t   (:,i_proma) 
       profiles_d (i_proma) % q   => p__q   (:,i_proma) 
       profiles_d (i_proma) % o3  => p__o3  (:,i_proma) 
       profiles_d (i_proma) % clw => p__clw (:,i_proma)

       profiles_tl (i_proma) % nlevels = coef_pointer % nlevels 
       profiles_tl (i_proma) % p   => ptl__p   (:,i_proma)  
       profiles_tl (i_proma) % t   => ptl__t   (:,i_proma) 
       profiles_tl (i_proma) % q   => ptl__q   (:,i_proma) 
       profiles_tl (i_proma) % o3  => ptl__o3  (:,i_proma) 
       profiles_tl (i_proma) % clw => ptl__clw (:,i_proma)
    enddo

    do i_proma = 1, kproma
       cld_profiles_d (i_proma) % nlevels = kflevg 
       cld_profiles_d (i_proma) % p   => cp__p    (:,i_proma)
       cld_profiles_d (i_proma) % ph  => cp__ph   (:,i_proma)
       cld_profiles_d (i_proma) % t   => cp__t    (:,i_proma)
       cld_profiles_d (i_proma) % cc  => cp__cc   (:,i_proma)
       cld_profiles_d (i_proma) % clw => cp__clw  (:,i_proma)
       cld_profiles_d (i_proma) % ciw => cp__ciw  (:,i_proma)
       cld_profiles_d (i_proma) % rain=> cp__rain (:,i_proma)
       cld_profiles_d (i_proma) % sp  => cp__sp   (:,i_proma)

       cld_profiles_tl (i_proma) % nlevels = kflevg 
       cld_profiles_tl (i_proma) % p   => cptl__p    (:,i_proma)
       cld_profiles_tl (i_proma) % ph  => cptl__ph   (:,i_proma)
       cld_profiles_tl (i_proma) % t   => cptl__t    (:,i_proma)
       cld_profiles_tl (i_proma) % cc  => cptl__cc   (:,i_proma)
       cld_profiles_tl (i_proma) % clw => cptl__clw  (:,i_proma)
       cld_profiles_tl (i_proma) % ciw => cptl__ciw  (:,i_proma)
       cld_profiles_tl (i_proma) % rain=> cptl__rain (:,i_proma)
       cld_profiles_tl (i_proma) % sp  => cptl__sp   (:,i_proma)
    enddo
       
    radiance_d % clear_out   => r__clear_out
    radiance_d % out         => r__out
    radiance_d % out_clear   => r__out_clear
    radiance_d % total_out   => r__total_out
    radiance_d % clear       => r__clear
    radiance_d % cloudy      => r__cloudy
    radiance_d % total       => r__total
    radiance_d % bt          => r__bt
    radiance_d % bt_clear    => r__bt_clear
    radiance_d % upclear     => r__upclear
    radiance_d % dnclear     => r__dnclear
    radiance_d % reflclear   => r__reflclear
    radiance_d % overcast    => r__overcast
    radiance_d % downcld     => r__downcld

    radiance_tl % clear_out   => rtl__clear_out
    radiance_tl % out         => rtl__out
    radiance_tl % out_clear   => rtl__out_clear
    radiance_tl % total_out   => rtl__total_out
    radiance_tl % clear       => rtl__clear
    radiance_tl % cloudy      => rtl__cloudy
    radiance_tl % total       => rtl__total
    radiance_tl % bt          => rtl__bt
    radiance_tl % bt_clear    => rtl__bt_clear
    radiance_tl % upclear     => rtl__upclear
    radiance_tl % dnclear     => rtl__dnclear
    radiance_tl % reflclear   => rtl__reflclear
    radiance_tl % overcast    => rtl__overcast
    radiance_tl % downcld     => rtl__downcld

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
       
       !* These surface parameters were previously ignored in the TL
       t_2m_tl  = p1d_x_xt_tl (i_proma,7*kflevg+1)
       q_2m_tl  = p1d_x_xt_tl (i_proma,7*kflevg+2)
       u_10m_tl = p1d_x_tl    (i_proma,2*kflevg+1)
       v_10m_tl = p1d_x_tl    (i_proma,2*kflevg+2)
       p_sfc_tl = p1d_x_xt_tl (i_proma,7*kflevg+9)
       t_sfc_tl = p1d_x_xt_tl (i_proma,7*kflevg+10)
     
     
       profiles_d (i_proma) % p   (:) = coef_pointer % ref_prfl_p (:)
       profiles_d (i_proma) % clw (:) = 0.0_JPRB   ! warning
       profiles_d (i_proma) % o3  (:) = 1.0e-7_JPRB   ! warning
       profiles_d (i_proma) % s2m % p = p_sfc_d / 100.0_JPRB
       profiles_d (i_proma) % s2m % q = q_2m_d * q_mixratio_to_ppmv
       profiles_d (i_proma) % s2m % o = 0.0_JPRB
       profiles_d (i_proma) % s2m % t = t_2m_d  
       profiles_d (i_proma) % s2m % u = u_10m_d 
       profiles_d (i_proma) % s2m % v = v_10m_d 
       profiles_d (i_proma) % skin % surftype  = int (1.0_JPRB - ls_d)   
       profiles_d (i_proma) % skin % t         = t_sfc_d 
       profiles_d (i_proma) % skin % fastem(:) = fastem_land_coeff (:)

       profiles_d (i_proma) % ozone_data = .false. ! warning
       profiles_d (i_proma) % co2_data   = .false.
       profiles_d (i_proma) % clw_data   = .false.
       profiles_d (i_proma) % zenangle   = zenangle
       profiles_d (i_proma) % azangle    = 0.0_JPRB    ! default value
       profiles_d (i_proma) % ctp        = 500.0_JPRB  ! default value
       profiles_d (i_proma) % cfraction  =   0.0_JPRB  ! default value

       profiles_tl (i_proma) % p   (:) = 0.0_JPRB
       profiles_tl (i_proma) % clw (:) = 0.0_JPRB 
       profiles_tl (i_proma) % o3  (:) = 0.0_JPRB
       profiles_tl (i_proma) % s2m % p = p_sfc_tl / 100.0_JPRB
       profiles_tl (i_proma) % s2m % q = q_2m_tl * q_mixratio_to_ppmv
       profiles_tl (i_proma) % s2m % o = 0.0_JPRB
       profiles_tl (i_proma) % s2m % t = t_2m_tl
       profiles_tl (i_proma) % s2m % u = u_10m_tl
       profiles_tl (i_proma) % s2m % v = v_10m_tl 
       profiles_tl (i_proma) % skin % surftype  = 0.0_JPRB   
       profiles_tl (i_proma) % skin % t         = t_sfc_tl
       profiles_tl (i_proma) % skin % fastem(:) = 0.0_JPRB

       profiles_tl (i_proma) % ozone_data = .false. ! warning
       profiles_tl (i_proma) % co2_data   = .false.
       profiles_tl (i_proma) % clw_data   = .false.
       profiles_tl (i_proma) % zenangle   = 0.0_JPRB
       profiles_tl (i_proma) % azangle    = 0.0_JPRB  
       profiles_tl (i_proma) % ctp        = 0.0_JPRB 
       profiles_tl (i_proma) % cfraction  = 0.0_JPRB 

       !* Control variable + other fields 
       cld_profiles_d (i_proma) % ph   (1:kflevg+1) = phys_ph_d   (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_d (i_proma) % p    (1:kflevg)   = phys_p_d    (i_proma,1:kflevg)   / 100.0_JPRB
       cld_profiles_d (i_proma) % t    (1:kflevg)   = p1d_x_d     (i_proma,         1:  kflevg)  
       cld_profiles_d (i_proma) % rain (1:kflevg)   = p1d_x_xt_d  (i_proma,2*kflevg+1:3*kflevg)
       cld_profiles_d (i_proma) % sp   (1:kflevg)   = p1d_x_xt_d  (i_proma,3*kflevg+1:4*kflevg)                                           
       cld_profiles_d (i_proma) % clw  (1:kflevg)   = p1d_x_xt_d  (i_proma,4*kflevg+1:5*kflevg)
       cld_profiles_d (i_proma) % ciw  (1:kflevg)   = p1d_x_xt_d  (i_proma,5*kflevg+1:6*kflevg)                                         
       cld_profiles_d (i_proma) % cc   (1:kflevg)   = p1d_x_xt_d  (i_proma,6*kflevg+1:7*kflevg)
    
       cld_profiles_tl (i_proma) % ph   (1:kflevg+1) = phys_ph_tl   (i_proma,1:kflevg+1) / 100.0_JPRB
       cld_profiles_tl (i_proma) % p    (1:kflevg)   = phys_p_tl    (i_proma,1:kflevg)   / 100.0_JPRB
       cld_profiles_tl (i_proma) % t    (1:kflevg)   = p1d_x_tl     (i_proma,         1:  kflevg)  
       cld_profiles_tl (i_proma) % rain (1:kflevg)   = p1d_x_xt_tl  (i_proma,2*kflevg+1:3*kflevg)
       cld_profiles_tl (i_proma) % sp   (1:kflevg)   = p1d_x_xt_tl  (i_proma,3*kflevg+1:4*kflevg)                                           
       cld_profiles_tl (i_proma) % clw  (1:kflevg)   = p1d_x_xt_tl  (i_proma,4*kflevg+1:5*kflevg)
       cld_profiles_tl (i_proma) % ciw  (1:kflevg)   = p1d_x_xt_tl  (i_proma,5*kflevg+1:6*kflevg)                                         
       cld_profiles_tl (i_proma) % cc   (1:kflevg)   = p1d_x_xt_tl  (i_proma,6*kflevg+1:7*kflevg)
    
       !* Convert kg/kg to ppmv
       q_ppmv_d (1:kflevg) = p1d_x_d (i_proma,kflevg+1:2*kflevg) * q_mixratio_to_ppmv

       ! Interpolate input profile to rttov pressure levels
       call rttov_intex (kflevg                           , &                        
                      &  coef_pointer%nlevels               , &             
                      &  cld_profiles_d (i_proma) % p     , &   
                      &  profiles_d     (i_proma) % p     , &   
                      &  p1d_x_d        (i_proma,1:kflevg), &    
                      &  profiles_d     (i_proma) % t)
     
       call rttov_intex (kflevg                           , &
                      &  coef_pointer%nlevels               , &
                      &  cld_profiles_d (i_proma) % p     , &
                      &  profiles_d     (i_proma) % p     , &
                      &  q_ppmv_d       (1:kflevg)        , &
                      &  profiles_d     (i_proma) % q)

       q_ppmv_tl (1:kflevg) = p1d_x_tl (i_proma,kflevg+1:2*kflevg) * q_mixratio_to_ppmv

       ! Interpolate input profile to rttov pressure levels
       call rttov_intex_tl (kflevg                            , &                        
                         &  coef_pointer%nlevels                , &             
                         &  cld_profiles_tl (i_proma) % p     , &   
                         &  profiles_tl     (i_proma) % p     , &   
                         &  p1d_x_tl        (i_proma,1:kflevg), &    
                         &  profiles_tl     (i_proma) % t     , &
                         &  cld_profiles_d  (i_proma) % p     , &   
                         &  profiles_d      (i_proma) % p     , &   
                         &  p1d_x_d         (i_proma,1:kflevg), &    
                         &  profiles_d      (i_proma) % t)
     
       call rttov_intex_tl (kflevg                            , &
                         &  coef_pointer%nlevels                , &
                         &  cld_profiles_tl (i_proma) % p     , &
                         &  profiles_tl     (i_proma) % p     , &
                         &  q_ppmv_tl       (1:kflevg)        , &
                         &  profiles_tl     (i_proma) % q     , &
                         &  cld_profiles_d  (i_proma) % p     , &
                         &  profiles_d      (i_proma) % p     , &
                         &  q_ppmv_d        (1:kflevg)        , &
                         &  profiles_d      (i_proma) % q)
    end do    

    !* RTTOVSCATT
    call rttov_scatt_tl (errorstatus,          & ! out 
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
                       & profiles_tl,          & ! in
                       & cld_profiles_tl,      & ! in
                       & emissivity_tl,        & ! inout
                       & radiance_d,           & ! inout
                       & radiance_tl)            ! inout 

    do i_proma = 1, kproma
       if (errorstatus (i_proma) == errorstatus_fatal) then
           write (nulerr,*) 'ONEDVAR_OBSOP_TL_RTTOV: rttov_scatt error for profile', i_proma
       endif

       p1d_y_d  (i_proma,1:k1d_y) = radiance_d  % out (1:k1d_y)       
       p1d_y_tl (i_proma,1:k1d_y) = radiance_tl % out (1:k1d_y)    
    end do    
    
    if (lhook) call dr_hook ('ONEDVAR_OBSOP_TL_RTTOV',1,zhook_handle)
    
    END SUBROUTINE onedvar_obsop_tl_rttov
