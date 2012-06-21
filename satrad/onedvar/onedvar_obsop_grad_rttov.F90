    subroutine onedvar_obsop_grad_rttov (n1d_x, n1d_y, n1d_z, &        
                                      &  kflevg             , &            ! in: levels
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
!

!**** MODULES
    use yomlun       , only: nulout, nulerr

!* KIND     
    use parkind1     , only: jpim, jprb
    use yomhook      , only: lhook,   dr_hook

!* IFS
    use onedvar_const, only: zenangle, fastem_ocean, fastem_land_coeff, rl, &
                           & coef_rttov, coef_scatt, nchan_obs, nch_obs
    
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
    integer (kind=jpim), intent    (in)                       :: n1d_x, n1d_y, n1d_z, kflevg
    real    (kind=jprb), intent    (in), dimension (n1d_y)    :: pdj_o   
    real    (kind=jprb), intent   (out), dimension (n1d_y)    :: p1d_y   
    real    (kind=jprb), intent    (in), dimension (n1d_x)    :: p1d_x_d
    real    (kind=jprb), intent (inout), dimension (n1d_x)    :: p1d_x
    real    (kind=jprb), intent (inout), dimension (n1d_z)    :: p1d_x_xt_d
    real    (kind=jprb), intent (inout), dimension (n1d_z)    :: p1d_x_xt
    real    (kind=jprb), intent    (in), dimension (kflevg+1) :: phys_ph_d
    real    (kind=jprb), intent    (in), dimension (kflevg)   :: phys_p_d
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)       , allocatable :: profiles_d     (:), profiles     (:)
    type (profile_cloud_type) , allocatable :: cld_profiles_d (:), cld_profiles (:)
    type (radiance_cloud_type)              :: radiance_d        , radiance    
    type (transmission_type)                :: transmission_d
    
    type (rttov_coef      ), pointer :: coef_pointer         ! coefficients 
    type (rttov_scatt_coef), pointer :: scatt_coef_pointer   ! coefficients 

    real    (kind=jprb), allocatable :: emissivity_d (:), emissivity (:)
    integer (kind=jpim), allocatable :: polarisations (:,:)   
    integer (kind=jpim), allocatable :: frequencies   (:) 
    integer (kind=jpim), allocatable :: channels      (:), lchan     (:)
    integer (kind=jpim), allocatable :: lprofiles     (:)
    logical            , allocatable :: calcemiss     (:)

!* OTHER                      
    integer (kind=jpim) :: nchan_act    
    integer (kind=jpim) :: nprofiles, nfrequencies, nchannels, nbtout, errorstatus(1)
    integer (kind=jpim) :: i_y, i_lev, i_print, i_prof, i_chan, i_polid, i_channels, i_btout
    real    (kind=jprb) :: t_2m, q_2m, td_2m, u_10m, v_10m, ls, p_sfc, t_sfc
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

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_GRAD_RTTOV',0,zhook_handle)

!* Set-up
    i_print         = 0
    errorstatus (:) = errorstatus_success
    p1d_y       (:) = 0.0_JPRB    
    nprofiles       = 1        

    coef_pointer       => coef_rttov
    scatt_coef_pointer => coef_scatt
    
!* Set-up RTTOV dimensions/indices
    i_channels = 0
    i_btout    = 0
    
    do i_prof = 1, nprofiles
       do i_y = 1, n1d_y
          i_polid    = coef_rttov % fastem_polar (i_y) + 1
          i_channels = i_channels + npolar_compute (i_polid)
          i_btout    = i_btout    + npolar_return  (i_polid)
       end do
    end do
          
    nchannels    = i_channels
    nbtout       = i_btout
    nfrequencies = nprofiles * nchannels
  
    allocate (channels         (nfrequencies))
    allocate (polarisations    (nchannels,3))
    allocate (frequencies      (nbtout))
    allocate (lprofiles        (nfrequencies))
    allocate (emissivity_d     (nchannels))
    allocate (emissivity       (nchannels))
    allocate (calcemiss        (nchannels))
    allocate (lchan            (nfrequencies))

!* Set active channels
    nchan_act = 0
    lchan (:) = 0
    do i_chan = 1, nchan_obs
       if (nch_obs (i_chan) /= 0) then
           nchan_act = nchan_act + 1
           lchan (nchan_act) = i_chan
       end if 
    end do
    if (nchan_act /= nchannels) then
        write (nulerr,*) ' ONEDVAR_OBSOP_GRAD_RTTOV: Mismatch in channel number dimensions',&
	&  nchan_act, nchannels
        return
    endif
    
!* Set index arrays
    channels  (1:n1d_y) = lchan (1:n1d_y)
    lprofiles (1:n1d_y) = nprofiles
    
    call onedvar_set_rtindex (nprofiles, n1d_y, nchannels, nfrequencies, nbtout, &
                            & coef_pointer, &
                            & polarisations, frequencies, emissivity_d)

    lprofiles (1:n1d_y) = nprofiles
    calcemiss (1:n1d_y) = emissivity_d (1:n1d_y) < 0.01_JPRB

!* Allocate RTTOV/RTTOVSCATT arrays
    allocate (transmission_d % tau_surf       (nchannels))
    allocate (transmission_d % tau_layer      (coef_rttov % nlevels, nchannels))
    allocate (transmission_d % od_singlelayer (coef_rttov % nlevels, nchannels))
 
    allocate (profiles (nprofiles))
    profiles (nprofiles) % nlevels = coef_rttov % nlevels 
    allocate (profiles (nprofiles) % p   (coef_rttov % nlevels))
    allocate (profiles (nprofiles) % t   (coef_rttov % nlevels))
    allocate (profiles (nprofiles) % q   (coef_rttov % nlevels))
    allocate (profiles (nprofiles) % o3  (coef_rttov % nlevels))
    allocate (profiles (nprofiles) % clw (coef_rttov % nlevels))
    profiles (nprofiles) % p (:) = coef_rttov % ref_prfl_p (:)

    allocate (profiles_d (nprofiles))
    profiles_d (nprofiles) % nlevels =  coef_rttov % nlevels 
    allocate   (profiles_d (nprofiles) % p   (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % t   (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % q   (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % o3  (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % clw (coef_rttov % nlevels))
    profiles_d (nprofiles) % p (:) = coef_rttov % ref_prfl_p (:)

    allocate (cld_profiles (nprofiles))
    cld_profiles (nprofiles) % nlevels = kflevg 
    allocate (cld_profiles (nprofiles) % p    (kflevg  ))
    allocate (cld_profiles (nprofiles) % ph   (kflevg+1))
    allocate (cld_profiles (nprofiles) % t    (kflevg  ))
    allocate (cld_profiles (nprofiles) % cc   (kflevg  ))
    allocate (cld_profiles (nprofiles) % clw  (kflevg  ))
    allocate (cld_profiles (nprofiles) % ciw  (kflevg  ))
    allocate (cld_profiles (nprofiles) % rain (kflevg  ))
    allocate (cld_profiles (nprofiles) % sp   (kflevg  ))
 
    allocate (cld_profiles_d (nprofiles))
    cld_profiles_d (nprofiles) % nlevels = kflevg 
    allocate (cld_profiles_d (nprofiles) % p    (kflevg  ))
    allocate (cld_profiles_d (nprofiles) % ph   (kflevg+1))
    allocate (cld_profiles_d (nprofiles) % t    (kflevg  ))
    allocate (cld_profiles_d (nprofiles) % cc   (kflevg  ))
    allocate (cld_profiles_d (nprofiles) % clw  (kflevg  ))
    allocate (cld_profiles_d (nprofiles) % ciw  (kflevg  ))
    allocate (cld_profiles_d (nprofiles) % rain (kflevg  ))
    allocate (cld_profiles_d (nprofiles) % sp   (kflevg  ))

    allocate (radiance % clear     (nchannels))
    allocate (radiance % cloudy    (nchannels))
    allocate (radiance % total     (nchannels))
    allocate (radiance % bt        (nchannels))
    allocate (radiance % bt_clear  (nchannels))
    allocate (radiance % upclear   (nchannels))
    allocate (radiance % dnclear   (nchannels))
    allocate (radiance % reflclear (nchannels))
    allocate (radiance % overcast  (kflevg, nchannels))
    allocate (radiance % freq_used (nchannels))

    allocate (radiance % clear_out (nbtout))
    allocate (radiance % out       (nbtout))
    allocate (radiance % out_clear (nbtout))
    allocate (radiance % total_out (nbtout))

    allocate (radiance_d % clear     (nchannels))
    allocate (radiance_d % cloudy    (nchannels))
    allocate (radiance_d % total     (nchannels))
    allocate (radiance_d % bt        (nchannels))
    allocate (radiance_d % bt_clear  (nchannels))
    allocate (radiance_d % upclear   (nchannels))
    allocate (radiance_d % dnclear   (nchannels))  
    allocate (radiance_d % reflclear (nchannels))
    allocate (radiance_d % overcast  (kflevg, nchannels))
    allocate (radiance_d % freq_used (nchannels))

    allocate (radiance_d % clear_out (nbtout))
    allocate (radiance_d % out       (nbtout))
    allocate (radiance_d % out_clear (nbtout))
    allocate (radiance_d % total_out (nbtout))

!* Fill in RTTOV/RTTOVSCATT arrays once per profile
    t_2m  = p1d_x_xt_d (7*kflevg+1)
    q_2m  = p1d_x_xt_d (7*kflevg+2)
    td_2m = p1d_x_xt_d (7*kflevg+3)
    u_10m = p1d_x_xt_d (7*kflevg+4)
    v_10m = p1d_x_xt_d (7*kflevg+5)
    ls    = p1d_x_xt_d (7*kflevg+10)
    p_sfc = p1d_x_xt_d (7*kflevg+11)
    t_sfc = p1d_x_xt_d (7*kflevg+12)
       
    call satur (1, 1, 1, 1, 1, p_sfc, td_2m, q_2m, 2)
       
    profiles_d (nprofiles) % clw (:) = 0.0_JPRB   ! warning
    profiles_d (nprofiles) % o3  (:) = 0.0_JPRB   ! warning
    profiles_d (nprofiles) % s2m % p = p_sfc / 100.0_JPRB
    profiles_d (nprofiles) % s2m % q = q_2m * q_mixratio_to_ppmv
    profiles_d (nprofiles) % s2m % o = 0.0_JPRB
    profiles_d (nprofiles) % s2m % t = t_2m  
    profiles_d (nprofiles) % s2m % u = u_10m 
    profiles_d (nprofiles) % s2m % v = v_10m 
    profiles_d (nprofiles) % skin % surftype  = int (1.0_JPRB - ls)   
    profiles_d (nprofiles) % skin % t         = t_sfc 
    profiles_d (nprofiles) % skin % fastem(:) = fastem_land_coeff (:)

    profiles_d (nprofiles) % ozone_data = .false. ! warning
    profiles_d (nprofiles) % co2_data   = .false.
    profiles_d (nprofiles) % clw_data   = .false.
    profiles_d (nprofiles) % zenangle   = zenangle
    profiles_d (nprofiles) % azangle    =   0.0_JPRB  ! default value
    profiles_d (nprofiles) % ctp        = 500.0_JPRB  ! default value
    profiles_d (nprofiles) % cfraction  =   0.0_JPRB  ! default value

    cld_profiles_d (nprofiles) % ph (1:kflevg+1) = phys_ph_d (1:kflevg+1) / 100.0_JPRB
    cld_profiles_d (nprofiles) % p  (1:kflevg)   = phys_p_d  (1:kflevg)   / 100.0_JPRB       

!* Control variable + other fields 
    cld_profiles_d (nprofiles) % t    (1:kflevg) = p1d_x_d    (         1:  kflevg)  
    cld_profiles_d (nprofiles) % rain (1:kflevg) = p1d_x_xt_d (2*kflevg+1:3*kflevg)
    cld_profiles_d (nprofiles) % sp   (1:kflevg) = p1d_x_xt_d (3*kflevg+1:4*kflevg)                                           
    cld_profiles_d (nprofiles) % clw  (1:kflevg) = p1d_x_xt_d (4*kflevg+1:5*kflevg)
    cld_profiles_d (nprofiles) % ciw  (1:kflevg) = p1d_x_xt_d (5*kflevg+1:6*kflevg)                                         
    cld_profiles_d (nprofiles) % cc   (1:kflevg) = p1d_x_xt_d (6*kflevg+1:7*kflevg)

!* Convert kg/kg to ppmv
    q_ppmv_d (1:kflevg) = p1d_x_d (kflevg+1:2*kflevg) * q_mixratio_to_ppmv

! Interpolate input profile to rttov pressure levels
    call rttov_intex (kflevg                        , &                        
                   &  coef_rttov%nlevels            , &             
                   &  cld_profiles_d (nprofiles) % p, &   
                   &  profiles_d     (nprofiles) % p, &   
                   &  p1d_x_d        (1:kflevg)     , &    
                   &  profiles_d     (nprofiles) % t)
     
    call rttov_intex (kflevg                        , &
                   &  coef_rttov%nlevels            , &
                   &  cld_profiles_d (nprofiles) % p, &
                   &  profiles_d     (nprofiles) % p, &
                   &  q_ppmv_d       (:)            , &
                   &  profiles_d     (nprofiles) % q)
!* RTTOVSCATT
    call rttov_scatt (errorstatus,        & ! out
                    & nfrequencies,       & ! in
                    & nchannels,          & ! in
                    & nbtout,             & ! in
                    & nprofiles,          & ! in
                    & channels,           & ! in
                    & polarisations,      & ! in
                    & lprofiles,          & ! in
                    & profiles_d,         & ! inout  (to invalid clw absorption)
                    & cld_profiles_d,     & ! in
                    & coef_pointer      , & ! in
                    & scatt_coef_pointer, & ! in
                    & calcemiss,          & ! in
                    & emissivity_d,       & ! inout
                    & transmission_d,     & ! inout
                    & radiance_d )          ! inout 

    p1d_y (1:n1d_y) = radiance_d % out (1:n1d_y)
    
    if (errorstatus (nprofiles) == errorstatus_fatal) then
        write (nulerr,*) 'ONEDVAR_OBSOP_GRAD_RTTOV: rttov_scatt error for profile', nprofiles
        return
    endif	
    
!* ADJOINTS    
!* increments for radiance
    radiance % total     (:)   = 0.0_JPRB
    radiance % bt        (:)   = 0.0_JPRB
    radiance % bt_clear  (:)   = 0.0_JPRB
    radiance % out       (:)   = pdj_o (:)
    radiance % clear     (:)   = 0.0_JPRB
    radiance % cloudy    (:)   = 0.0_JPRB
    radiance % upclear   (:)   = 0.0_JPRB
    radiance % dnclear   (:)   = 0.0_JPRB
    radiance % reflclear (:)   = 0.0_JPRB
    radiance % overcast  (:,:) = 0.0_JPRB
    radiance % clear_out (:)   = 0.0_JPRB
    radiance % out_clear (:)   = 0.0_JPRB
    radiance % total_out (:)   = 0.0_JPRB

!* increments for atmospheric variables
    profiles (nprofiles) % ozone_Data = .False.  ! no meaning
    profiles (nprofiles) % co2_Data   = .False.  ! no meaning
    profiles (nprofiles) % clw_Data   = .False.  ! no meaning 
    profiles (nprofiles) % zenangle   = -1       ! no meaning
    profiles (nprofiles) % azangle    = -1       ! no meaning
    profiles (nprofiles) % p   (:)    = 0.0_JPRB ! no tl on pressure levels
    profiles (nprofiles) % t   (:)    = 0.0_JPRB  
    profiles (nprofiles) % o3  (:)    = 0.0_JPRB 
    profiles (nprofiles) % clw (:)    = 0.0_JPRB  
    profiles (nprofiles) % q   (:)    = 0.0_JPRB
    
!* increments for surface variables
    profiles (nprofiles) % s2m % t = 0.0_JPRB
    profiles (nprofiles) % s2m % q = 0.0_JPRB
    profiles (nprofiles) % s2m % o = 0.0_JPRB
    profiles (nprofiles) % s2m % p = 0.0_JPRB
    profiles (nprofiles) % s2m % u = 0.0_JPRB 
    profiles (nprofiles) % s2m % v = 0.0_JPRB

!* increments for skin variables
    profiles (nprofiles) % skin % surftype  = -1  ! no meaning
    profiles (nprofiles) % skin % t         = 0.0_JPRB
    profiles (nprofiles) % skin % fastem(:) = 0.0_JPRB

!* increments for cloud variables
    profiles (nprofiles) % ctp       = 0.0_JPRB
    profiles (nprofiles) % cfraction = 0.0_JPRB
 
!* increments for cloud variables
    cld_profiles (nprofiles) % nlevels =  kflevg 
    cld_profiles (nprofiles) % p    (:) = 0.0_JPRB
    cld_profiles (nprofiles) % ph   (:) = 0.0_JPRB
    cld_profiles (nprofiles) % t    (:) = 0.0_JPRB
    cld_profiles (nprofiles) % cc   (:) = 0.0_JPRB
    cld_profiles (nprofiles) % clw  (:) = 0.0_JPRB
    cld_profiles (nprofiles) % ciw  (:) = 0.0_JPRB
    cld_profiles (nprofiles) % rain (:) = 0.0_JPRB
    cld_profiles (nprofiles) % sp   (:) = 0.0_JPRB 
 
!* increments for emissivity
    emissivity (:) = 0.0_JPRB
  
    call rttov_scatt_ad (errorstatus,        & ! out
                      &  nfrequencies,       & ! in
                      &  nchannels,          & ! in
                      &  nbtout,             & ! in
                      &  nprofiles,          & ! in
                      &  channels,           & ! in
                      &  polarisations,      & ! in
                      &  lprofiles,          & ! in
                      &  profiles_d,         & ! in
                      &  cld_profiles_d,     & ! in
                      &  coef_pointer,       & ! in
                      &  scatt_coef_pointer, & ! in
                      &  calcemiss,          & ! in
                      &  emissivity_d,       & ! inout
                      &  profiles,           & ! inout
                      &  cld_profiles,       & ! inout
                      &  emissivity,         & ! inout
                      &  radiance_d,         & ! inout
                      &  radiance            ) ! inout

    if (errorstatus (nprofiles) == errorstatus_fatal) then
        write (nulerr,*) 'ONEDVAR_OBSOP_GRAD: rttov_scatt_ad error for profile', nprofiles
        return
    endif	

!* convert (T,q)-input RTTOV profiles to model levels             
    call rttov_intex_ad (kflevg                        , & !in
                      &  coef_rttov % nlevels          , & !in 
                      &  cld_profiles   (nprofiles) % p, & !inout AD
                      &  profiles       (nprofiles) % p, & !inout AD
                      &  cld_profiles   (nprofiles) % t, & !inout AD
                      &  profiles       (nprofiles) % t, & !inout AD
                      &  cld_profiles_d (nprofiles) % p, & !in
                      &  profiles_d     (nprofiles) % p, & !in
                      &  p1d_x_d        (1:kflevg)     , & !in
                      &  profiles_d     (nprofiles) % t)   !out
      
    q_ppmv (:) = 0.0_JPRB       
    
    call rttov_intex_ad (kflevg                        , & !in
                      &  coef_rttov % nlevels          , & !in
                      &  cld_profiles   (nprofiles) % p, & !inout AD
                      &  profiles       (nprofiles) % p, & !inout AD
                      &  q_ppmv         (:)            , & !inout AD
                      &  profiles       (nprofiles) % q, & !inout AD
                      &  cld_profiles_d (nprofiles) % p, & !in
                      &  profiles_d     (nprofiles) % p, & !in
                      &  q_ppmv_d       (:)            , & !in
                      &  profiles_d     (nprofiles) % q)   !out

    p1d_x    (         1:  kflevg) = p1d_x    (         1:  kflevg) + cld_profiles (nprofiles) % t    (1:kflevg)    
    p1d_x    (  kflevg+1:2*kflevg) = p1d_x    (  kflevg+1:2*kflevg) + q_ppmv (1:kflevg) * q_mixratio_to_ppmv    
    p1d_x_xt (2*kflevg+1:3*kflevg) = p1d_x_xt (2*kflevg+1:3*kflevg) + cld_profiles (nprofiles) % rain (1:kflevg)
    p1d_x_xt (3*kflevg+1:4*kflevg) = p1d_x_xt (3*kflevg+1:4*kflevg) + cld_profiles (nprofiles) % sp   (1:kflevg)
    p1d_x_xt (4*kflevg+1:5*kflevg) = p1d_x_xt (4*kflevg+1:5*kflevg) + cld_profiles (nprofiles) % clw  (1:kflevg)
    p1d_x_xt (5*kflevg+1:6*kflevg) = p1d_x_xt (5*kflevg+1:6*kflevg) + cld_profiles (nprofiles) % ciw  (1:kflevg)
    p1d_x_xt (6*kflevg+1:7*kflevg) = p1d_x_xt (6*kflevg+1:7*kflevg) + cld_profiles (nprofiles) % cc   (1:kflevg)

    q_ppmv (:) = 0.0_JPRB             
    cld_profiles (nprofiles) % rain (:) = 0.0_JPRB
    cld_profiles (nprofiles) % sp   (:) = 0.0_JPRB
    cld_profiles (nprofiles) % clw  (:) = 0.0_JPRB
    cld_profiles (nprofiles) % ciw  (:) = 0.0_JPRB
    cld_profiles (nprofiles) % cc   (:) = 0.0_JPRB
    cld_profiles (nprofiles) % t    (:) = 0.0_JPRB

    deallocate (channels, polarisations, frequencies, lprofiles, calcemiss, lchan)
    deallocate (profiles_d, cld_profiles_d, profiles, cld_profiles, emissivity, emissivity_d)       

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_GRAD_RTTOV',1,zhook_handle)
    END SUBROUTINE onedvar_obsop_grad_rttov
