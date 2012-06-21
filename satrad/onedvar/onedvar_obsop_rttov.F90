    subroutine onedvar_obsop_rttov (n1d_x, n1d_y, n1d_z, &        
                                 &  kflevg             , &            ! in: levels
                                 &  p1d_x              , &            ! in: control vector
                                 &  p1d_x_xt           , &            ! in: extra fields
                                 &  phys_p_d           , &            ! in: pressure
                                 &  phys_ph_d          , &            ! in: pressure at i/f
                                 &  p1d_y)

!**** Observation operator for interface with RTTOV-8
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Set up indices for channels, frequencies, polarizations
!     2. Convert mixing ratios / fluxes to hydrometeor densities
!     3. Interpolate T,q-profiles to RTTOV levels
!     4. Call RTTOVSCATT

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
    real    (kind=jprb), intent    (in), dimension (n1d_x)    :: p1d_x
    real    (kind=jprb), intent (inout), dimension (n1d_z)    :: p1d_x_xt
    real    (kind=jprb), intent    (in), dimension (kflevg+1) :: phys_ph_d
    real    (kind=jprb), intent    (in), dimension (kflevg)   :: phys_p_d
    real    (kind=jprb), intent   (out), dimension (n1d_y)    :: p1d_y   
   
!* RTTOV/RTTOVSCATT   
    type (profile_type)       , allocatable :: profiles_d     (:)
    type (profile_cloud_type) , allocatable :: cld_profiles_d (:)
    type (radiance_cloud_type)              :: radiance_d             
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
    real    (kind=jprb), dimension (kflevg) :: q_ppmv_d
              
! adjustment variables
    real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "rttov_errorhandling.h"
#include "rttov_intex.h"
#include "rttov_scatt.h"
#include "onedvar_set_rtindex.h"

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_RTTOV',0,zhook_handle)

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
      
    allocate (channels      (nfrequencies))
    allocate (polarisations (nchannels,3))
    allocate (frequencies   (nbtout))
    allocate (lprofiles     (nfrequencies))
    allocate (emissivity_d  (nchannels))
    allocate (calcemiss     (nchannels))
    allocate (lchan         (nfrequencies))

!* Set active channels
    nchan_act = 0
    lchan (:) = 0
    do i_chan = 1, nchan_obs
       if (nch_obs (i_chan) /= 0) then
           nchan_act = nchan_act + 1
           lchan (nchan_act) = i_chan
       endif 
    end do
    if (nchan_act /= nchannels) then
        write (nulerr,*) ' ONEDVAR_OBSOP_RTTOV: Mismatch in channel number dimensions', &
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
 
    allocate (profiles_d (nprofiles))
    profiles_d (nprofiles) % nlevels =  coef_rttov % nlevels 
    allocate   (profiles_d (nprofiles) % p   (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % t   (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % q   (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % o3  (coef_rttov % nlevels))
    allocate   (profiles_d (nprofiles) % clw (coef_rttov % nlevels))

    profiles_d (nprofiles) % p (:) = coef_rttov % ref_prfl_p (:)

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

    cld_profiles_d (nprofiles) % ph (1:kflevg+1)  = phys_ph_d (1:kflevg+1) / 100.0_JPRB
    cld_profiles_d (nprofiles) % p  (1:kflevg)    = phys_p_d  (1:kflevg)   / 100.0_JPRB
       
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
    t_2m  = p1d_x_xt (7*kflevg+1)
    q_2m  = p1d_x_xt (7*kflevg+2)
    td_2m = p1d_x_xt (7*kflevg+3)
    u_10m = p1d_x_xt (7*kflevg+4)
    v_10m = p1d_x_xt (7*kflevg+5)
    ls    = p1d_x_xt (7*kflevg+10)
    p_sfc = p1d_x_xt (7*kflevg+11)
    t_sfc = p1d_x_xt (7*kflevg+12)
       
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
    profiles_d (nprofiles) % azangle    = 0.0_JPRB    ! default value
    profiles_d (nprofiles) % zenangle   = zenangle
    profiles_d (nprofiles) % azangle    = 0.0_JPRB    ! default value
    profiles_d (nprofiles) % ctp        = 500.0_JPRB  ! default value
    profiles_d (nprofiles) % cfraction  =   0.0_JPRB  ! default value

!* Control variable + other fields 
    cld_profiles_d (nprofiles) % t    (1:kflevg) = p1d_x    (         1:  kflevg)  
    cld_profiles_d (nprofiles) % rain (1:kflevg) = p1d_x_xt (2*kflevg+1:3*kflevg)
    cld_profiles_d (nprofiles) % sp   (1:kflevg) = p1d_x_xt (3*kflevg+1:4*kflevg)                                           
    cld_profiles_d (nprofiles) % clw  (1:kflevg) = p1d_x_xt (4*kflevg+1:5*kflevg)
    cld_profiles_d (nprofiles) % ciw  (1:kflevg) = p1d_x_xt (5*kflevg+1:6*kflevg)                                         
    cld_profiles_d (nprofiles) % cc   (1:kflevg) = p1d_x_xt (6*kflevg+1:7*kflevg)
    
!* Convert kg/kg to ppmv
    q_ppmv_d (1:kflevg) = p1d_x (kflevg+1:2*kflevg) * q_mixratio_to_ppmv

! Interpolate input profile to rttov pressure levels
    call rttov_intex (kflevg                        , &                        
                   &  coef_rttov%nlevels            , &             
                   &  cld_profiles_d (nprofiles) % p, &   
                   &  profiles_d     (nprofiles) % p, &   
                   &  p1d_x          (1:kflevg)     , &    
                   &  profiles_d     (nprofiles) % t)
     
    call rttov_intex (kflevg                        , &
                   &  coef_rttov%nlevels            , &
                   &  cld_profiles_d (nprofiles) % p, &
                   &  profiles_d     (nprofiles) % p, &
                   &  q_ppmv_d       (1:kflevg)     , &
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

    if (errorstatus (nprofiles) == errorstatus_fatal) then
        write (nulerr,*) 'ONEDVAR_OBSOP_RTTOV: rttov_scatt error for profile', nprofiles
        return
    endif	
	
    p1d_y (1:n1d_y) = radiance_d % out (1:n1d_y)
      
    deallocate (channels, polarisations, frequencies, lprofiles, calcemiss, lchan)
    deallocate (profiles_d, cld_profiles_d, emissivity_d)       

    if (lhook) call dr_hook ('ONEDVAR_OBSOP_RTTOV',1,zhook_handle)
    END SUBROUTINE onedvar_obsop_rttov
