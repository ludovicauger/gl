    subroutine rttov_scattad_test (kflevg, kproma, &
                                 & nfrequencies, nchannels, nbtout, coef_rttov, coef_scatt, &
                                 & lprofiles                      , & 
                                 & lsprofiles                     , & 
                                 & channels                       , & 
                                 & frequencies                    , & 
                                 & polarisations                  , & 
                                 & emissivity_fw                  , &
				 & profiles_fw                    , &
				 & cld_profiles_fw)       

    Use rttov_const, only :   &
     &  errorstatus_fatal,    &
     &  errorstatus_success,  &
     &  fastem_sp           
       
    Use mod_cparam, only :   &
     &  q_mixratio_to_ppmv

    Use rttov_types, only :   &
     &  rttov_coef           ,&
     &  rttov_scatt_coef     ,&
     &  profile_type         ,&
     &  profile_cloud_type   ,&
     &  radiance_cloud_type 
     
     
!**** MODULES
    use yomlun     , only: nulout, nulerr      

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook,   dr_hook

    implicit none
  
    integer (kind=jpim), intent (in) :: kflevg, kproma, nfrequencies, nchannels, nbtout
    integer (kind=jpim), intent (in), dimension (nchannels,3)  :: polarisations
    integer (kind=jpim), intent (in), dimension (nfrequencies) :: channels    
    integer (kind=jpim), intent (in), dimension (nchannels)    :: frequencies    
    integer (kind=jpim), intent (in), dimension (nfrequencies) :: lprofiles    
    integer (kind=jpim), intent (in), dimension (nchannels)    :: lsprofiles    

    type (rttov_coef      ), intent (inout) :: coef_rttov        
    type (rttov_scatt_coef), intent (inout) :: coef_scatt  

    real (kind=jprb), dimension (nchannels),  Intent (inout) :: emissivity_fw 
    
    Type (profile_Type),        Intent (inout) :: profiles_fw     (kproma)  ! Atmospheric profiles
    Type (profile_cloud_Type),  Intent (inout) :: cld_profiles_fw (kproma)  ! Cloud profiles with NWP levels
  
!* FW
    type (radiance_cloud_type)  :: radiance_fw  
               
    real (kind=jprb), target :: rfw__clear_out (nbtout)
    real (kind=jprb), target :: rfw__out       (nbtout)
    real (kind=jprb), target :: rfw__out_clear (nbtout)
    real (kind=jprb), target :: rfw__total_out (nbtout)
    real (kind=jprb), target :: rfw__clear     (nchannels)
    real (kind=jprb), target :: rfw__cloudy    (nchannels)
    real (kind=jprb), target :: rfw__total     (nchannels)
    real (kind=jprb), target :: rfw__bt        (nchannels)
    real (kind=jprb), target :: rfw__bt_clear  (nchannels)
    real (kind=jprb), target :: rfw__upclear   (nchannels)
    real (kind=jprb), target :: rfw__dnclear   (nchannels)
    real (kind=jprb), target :: rfw__reflclear (nchannels)
    real (kind=jprb), target :: rfw__freq_used (nchannels)
    real (kind=jprb), target :: rfw__overcast  (kflevg,nchannels)
    real (Kind=jprb), target :: rfw__downcld   (kflevg,nchannels)
    
!* TL   
    type (profile_type)        :: profiles_tl     (kproma)
    type (profile_cloud_type)  :: cld_profiles_tl (kproma)
    type (radiance_cloud_type) :: radiance_tl  
           
    real (kind=jprb), dimension (nchannels) :: emissivity_tl 

    real (kind=jprb), target :: ptl__p   (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: ptl__t   (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: ptl__q   (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: ptl__o3  (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: ptl__clw (coef_rttov%nlevels,kproma)

    real (kind=jprb), target :: cptl__p    (kflevg,kproma)
    real (kind=jprb), target :: cptl__ph   (kflevg+1,kproma)
    real (kind=jprb), target :: cptl__t    (kflevg,kproma)
    real (kind=jprb), target :: cptl__q    (kflevg,kproma)
    real (kind=jprb), target :: cptl__cc   (kflevg,kproma)
    real (kind=jprb), target :: cptl__clw  (kflevg,kproma)
    real (kind=jprb), target :: cptl__ciw  (kflevg,kproma)
    real (kind=jprb), target :: cptl__rain (kflevg,kproma)
    real (kind=jprb), target :: cptl__sp   (kflevg,kproma)
    
    real (kind=jprb), target :: rtl__clear_out (nbtout)
    real (kind=jprb), target :: rtl__out       (nbtout)
    real (kind=jprb), target :: rtl__out_clear (nbtout)
    real (kind=jprb), target :: rtl__total_out (nbtout)
    real (kind=jprb), target :: rtl__clear     (nchannels)
    real (kind=jprb), target :: rtl__cloudy    (nchannels)
    real (kind=jprb), target :: rtl__total     (nchannels)
    real (kind=jprb), target :: rtl__bt        (nchannels)
    real (kind=jprb), target :: rtl__bt_clear  (nchannels)
    real (kind=jprb), target :: rtl__upclear   (nchannels)
    real (kind=jprb), target :: rtl__dnclear   (nchannels)
    real (kind=jprb), target :: rtl__reflclear (nchannels)
    real (kind=jprb), target :: rtl__freq_used (nchannels)
    real (kind=jprb), target :: rtl__overcast  (kflevg,nchannels)
    real (Kind=jprb), target :: rtl__downcld   (kflevg,nchannels)
        
!* AD   
    type (profile_type)        :: profiles_ad     (kproma)
    type (profile_cloud_type)  :: cld_profiles_ad (kproma)
    type (radiance_cloud_type) :: radiance_ad  
                
    real (kind=jprb), dimension (nchannels) :: emissivity_ad 
    
    real (kind=jprb), target :: pad__p   (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: pad__t   (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: pad__q   (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: pad__o3  (coef_rttov%nlevels,kproma)
    real (kind=jprb), target :: pad__clw (coef_rttov%nlevels,kproma)

    real (kind=jprb), target :: cpad__p    (kflevg,kproma)
    real (kind=jprb), target :: cpad__ph   (kflevg+1,kproma)
    real (kind=jprb), target :: cpad__t    (kflevg,kproma)
    real (kind=jprb), target :: cpad__q    (kflevg,kproma)
    real (kind=jprb), target :: cpad__cc   (kflevg,kproma)
    real (kind=jprb), target :: cpad__clw  (kflevg,kproma)
    real (kind=jprb), target :: cpad__ciw  (kflevg,kproma)
    real (kind=jprb), target :: cpad__rain (kflevg,kproma)
    real (kind=jprb), target :: cpad__sp   (kflevg,kproma)

    real (kind=jprb), target :: rad__clear_out (nbtout)
    real (kind=jprb), target :: rad__out       (nbtout)
    real (kind=jprb), target :: rad__out_clear (nbtout)
    real (kind=jprb), target :: rad__total_out (nbtout)
    real (kind=jprb), target :: rad__clear     (nchannels)
    real (kind=jprb), target :: rad__cloudy    (nchannels)
    real (kind=jprb), target :: rad__total     (nchannels)
    real (kind=jprb), target :: rad__bt        (nchannels)
    real (kind=jprb), target :: rad__bt_clear  (nchannels)
    real (kind=jprb), target :: rad__upclear   (nchannels)
    real (kind=jprb), target :: rad__dnclear   (nchannels)
    real (kind=jprb), target :: rad__reflclear (nchannels)
    real (kind=jprb), target :: rad__freq_used (nchannels)
    real (kind=jprb), target :: rad__overcast  (kflevg,nchannels)
    real (Kind=jprb), target :: rad__downcld   (kflevg,nchannels)
    
!* OTHER                      
    logical :: calcemiss (nchannels)

    integer (kind=jpim) :: nchan_act
    integer (kind=jpim) :: errorstatus (kproma)
    integer (kind=jpim) :: i_lev, i_proma, i_chan, i_btout, i_lambda, i_fast 

    real    (kind=jprb) :: zepsilon, zdelta1, zdelta2, zz
    
    integer (kind=jpim), parameter :: jpks = kind (zz)

! adjustment variables
    real (kind=jprb) :: zhook_handle
    
#include "rttov_readcoeffs.h"
#include "rttov_readscattcoeffs.h"
#include "rttov_intex.h"
#include "rttov_intex_tl.h"
#include "rttov_scatt_tl.h"
#include "rttov_scatt_ad.h"
        
   if (lhook) call dr_hook ('RTTOV_SCATTAD_TEST',0,zhook_handle)

!* ADJOINT TEST ***********************************************************************************
!
!Allocate new profiles for TL/AD code
!
!* RTTOV/RTTOVSCATT arrays
   do i_proma = 1, kproma
      profiles_tl (i_proma) % nlevels =  coef_rttov % nlevels 
      profiles_tl (i_proma) % p   => ptl__p   (:,i_proma)  
      profiles_tl (i_proma) % t   => ptl__t   (:,i_proma) 
      profiles_tl (i_proma) % q   => ptl__q   (:,i_proma) 
      profiles_tl (i_proma) % o3  => ptl__o3  (:,i_proma) 
      profiles_tl (i_proma) % clw => ptl__clw (:,i_proma)
      
      cld_profiles_tl (i_proma) % nlevels = kflevg 
      cld_profiles_tl (i_proma) % p   => cptl__p    (:,i_proma)
      cld_profiles_tl (i_proma) % ph  => cptl__ph   (:,i_proma)
      cld_profiles_tl (i_proma) % t   => cptl__t    (:,i_proma)
      cld_profiles_tl (i_proma) % q   => cptl__q    (:,i_proma)
      cld_profiles_tl (i_proma) % cc  => cptl__cc   (:,i_proma)
      cld_profiles_tl (i_proma) % clw => cptl__clw  (:,i_proma)
      cld_profiles_tl (i_proma) % ciw => cptl__ciw  (:,i_proma)
      cld_profiles_tl (i_proma) % rain=> cptl__rain (:,i_proma)
      cld_profiles_tl (i_proma) % sp  => cptl__sp   (:,i_proma)

      profiles_ad (i_proma) % nlevels =  coef_rttov % nlevels 
      profiles_ad (i_proma) % p   => pad__p   (:,i_proma)  
      profiles_ad (i_proma) % t   => pad__t   (:,i_proma) 
      profiles_ad (i_proma) % q   => pad__q   (:,i_proma) 
      profiles_ad (i_proma) % o3  => pad__o3  (:,i_proma) 
      profiles_ad (i_proma) % clw => pad__clw (:,i_proma)
      
      cld_profiles_ad (i_proma) % nlevels = kflevg 
      cld_profiles_ad (i_proma) % p   => cpad__p    (:,i_proma)
      cld_profiles_ad (i_proma) % ph  => cpad__ph   (:,i_proma)
      cld_profiles_ad (i_proma) % t   => cpad__t    (:,i_proma)
      cld_profiles_ad (i_proma) % q   => cpad__q    (:,i_proma)
      cld_profiles_ad (i_proma) % cc  => cpad__cc   (:,i_proma)
      cld_profiles_ad (i_proma) % clw => cpad__clw  (:,i_proma)
      cld_profiles_ad (i_proma) % ciw => cpad__ciw  (:,i_proma)
      cld_profiles_ad (i_proma) % rain=> cpad__rain (:,i_proma)
      cld_profiles_ad (i_proma) % sp  => cpad__sp   (:,i_proma)
   enddo
       
   radiance_fw % overcast    => rfw__overcast
   radiance_fw % clear_out   => rfw__clear_out
   radiance_fw % out         => rfw__out
   radiance_fw % out_clear   => rfw__out_clear
   radiance_fw % total_out   => rfw__total_out
   radiance_fw % clear       => rfw__clear
   radiance_fw % cloudy      => rfw__cloudy
   radiance_fw % total       => rfw__total
   radiance_fw % bt          => rfw__bt
   radiance_fw % bt_clear    => rfw__bt_clear
   radiance_fw % upclear     => rfw__upclear
   radiance_fw % dnclear     => rfw__dnclear
   radiance_fw % reflclear   => rfw__reflclear
   radiance_fw % downcld     => rfw__downcld

   radiance_tl % overcast    => rtl__overcast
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
   radiance_tl % downcld     => rtl__downcld

   radiance_ad % overcast    => rad__overcast
   radiance_ad % clear_out   => rad__clear_out
   radiance_ad % out         => rad__out
   radiance_ad % out_clear   => rad__out_clear
   radiance_ad % total_out   => rad__total_out
   radiance_ad % clear       => rad__clear
   radiance_ad % cloudy      => rad__cloudy
   radiance_ad % total       => rad__total
   radiance_ad % bt          => rad__bt
   radiance_ad % bt_clear    => rad__bt_clear
   radiance_ad % upclear     => rad__upclear
   radiance_ad % dnclear     => rad__dnclear
   radiance_ad % reflclear   => rad__reflclear
   radiance_ad % downcld     => rad__downcld
   
   zepsilon = 0.01_JPRB

   errorstatus = errorstatus_success
       	 
!* Set perturbation
   do i_proma = 1, kproma	 
      cld_profiles_tl (i_proma) % p  (:) = cld_profiles_fw (i_proma) % p  (:) * zepsilon
      cld_profiles_tl (i_proma) % ph (:) = cld_profiles_fw (i_proma) % ph (:) * zepsilon

      cld_profiles_tl (i_proma) % t    (1:kflevg) = cld_profiles_fw (i_proma) % t    (1:kflevg) * zepsilon
      cld_profiles_tl (i_proma) % q    (1:kflevg) = cld_profiles_fw (i_proma) % q    (1:kflevg) * zepsilon
      cld_profiles_tl (i_proma) % cc   (1:kflevg) = cld_profiles_fw (i_proma) % cc   (1:kflevg) * zepsilon
      cld_profiles_tl (i_proma) % clw  (1:kflevg) = cld_profiles_fw (i_proma) % clw  (1:kflevg) * zepsilon
      cld_profiles_tl (i_proma) % ciw  (1:kflevg) = cld_profiles_fw (i_proma) % ciw  (1:kflevg) * zepsilon
      cld_profiles_tl (i_proma) % rain (1:kflevg) = cld_profiles_fw (i_proma) % rain (1:kflevg) * zepsilon
      cld_profiles_tl (i_proma) % sp   (1:kflevg) = cld_profiles_fw (i_proma) % sp   (1:kflevg) * zepsilon

      profiles_tl (i_proma) % p   (:) = 0.0_JPRB
      profiles_tl (i_proma) % clw (:) = profiles_fw (i_proma) % clw (:) * zepsilon
      profiles_tl (i_proma) % o3  (:) = profiles_fw (i_proma) % o3  (:) * zepsilon
      profiles_tl (i_proma) % s2m % p = profiles_fw (i_proma) % s2m % p * zepsilon
      profiles_tl (i_proma) % s2m % q = profiles_fw (i_proma) % s2m % q * zepsilon
      profiles_tl (i_proma) % s2m % o = profiles_fw (i_proma) % s2m % o * zepsilon
      profiles_tl (i_proma) % s2m % t = profiles_fw (i_proma) % s2m % t * zepsilon
      profiles_tl (i_proma) % s2m % u = profiles_fw (i_proma) % s2m % u * zepsilon
      profiles_tl (i_proma) % s2m % v = profiles_fw (i_proma) % s2m % v * zepsilon
	  
      profiles_tl (i_proma) % skin % surftype   = -1 
      profiles_tl (i_proma) % skin % t          = profiles_fw (i_proma) % skin % t          * zepsilon
      profiles_tl (i_proma) % skin % fastem (:) = profiles_fw (i_proma) % skin % fastem (:) * zepsilon

      profiles_tl (i_proma) % ozone_data = .false.    
      profiles_tl (i_proma) % co2_data   = .false.
      profiles_tl (i_proma) % clw_data   = .false.
      profiles_tl (i_proma) % zenangle   = -1
      profiles_tl (i_proma) % azangle    = -1

      profiles_tl (i_proma) % ctp        = profiles_fw (i_proma) % ctp       * zepsilon
      profiles_tl (i_proma) % cfraction  = profiles_fw (i_proma) % cfraction * zepsilon
   
      profiles_tl (i_proma) % t (:) = profiles_fw (i_proma) % t (:) * zepsilon
      profiles_tl (i_proma) % q (:) = profiles_fw (i_proma) % q (:) * zepsilon  
   enddo 
   
   emissivity_tl (1:nchannels) = emissivity_fw (1:nchannels) * zepsilon 
   calcemiss     (1:nchannels) = emissivity_fw (1:nchannels) < 0.01_JPRB
   
   errorstatus = errorstatus_success
       
   call rttov_scatt_tl (errorstatus,        &! out
                      & kflevg,             &! in
                      & coef_rttov%nlevels, &! in
                      & nfrequencies,       &! in
                      & nchannels,          &! in
                      & nbtout,             &! in
                      & kproma,             &! in
                      & polarisations,      &! in
                      & channels,           &! in
                      & frequencies,        &! in
                      & lprofiles,          &! in
                      & lsprofiles,         &! in
                      & profiles_fw,        &! inout  
                      & cld_profiles_fw,    &! in
                      & coef_rttov,         &! in
                      & coef_scatt,         &! in
                      & calcemiss,          &! in
                      & emissivity_fw,      &! inout
                      & profiles_tl,        &! in
                      & cld_profiles_tl,    &! in
                      & emissivity_tl,      &! inout
                      & radiance_fw,        &! inout
                      & radiance_tl )        ! inout 
			    
   If ( any( errorstatus(:) == errorstatus_fatal ) ) Then
       Do i_proma = 1, kproma
          If ( errorstatus (i_proma) == errorstatus_fatal ) Then
             write (NULERR, * ) 'rttov_scatt_tl error for profile', i_proma
          End If
       End Do
       Stop
   End If
	  
!* 1st scalar product			    
   zdelta1 = 0.0_JPRB
   
   do i_chan = 1, nbtout
      zdelta1 = zdelta1 + (radiance_tl % bt (i_chan)) ** 2.0_JPRB 
   enddo
  
!* Initialize gradients 
   do i_proma = 1, kproma	 
      cld_profiles_ad (i_proma) % p  (:) = 0.0_JPRB  
      cld_profiles_ad (i_proma) % ph (:) = 0.0_JPRB  

      cld_profiles_ad (i_proma) % t    (:) = 0.0_JPRB  
      cld_profiles_ad (i_proma) % q    (:) = 0.0_JPRB  
      cld_profiles_ad (i_proma) % cc   (:) = 0.0_JPRB  
      cld_profiles_ad (i_proma) % clw  (:) = 0.0_JPRB  
      cld_profiles_ad (i_proma) % ciw  (:) = 0.0_JPRB  
      cld_profiles_ad (i_proma) % rain (:) = 0.0_JPRB  
      cld_profiles_ad (i_proma) % sp   (:) = 0.0_JPRB  

      profiles_ad (i_proma) % p   (:) = 0.0_JPRB
      profiles_ad (i_proma) % t   (:) = 0.0_JPRB 
      profiles_ad (i_proma) % q   (:) = 0.0_JPRB 
      profiles_ad (i_proma) % clw (:) = 0.0_JPRB 
      profiles_ad (i_proma) % o3  (:) = 0.0_JPRB 
         
      profiles_ad (i_proma) % s2m % p = 0.0_JPRB 
      profiles_ad (i_proma) % s2m % q = 0.0_JPRB 
      profiles_ad (i_proma) % s2m % o = 0.0_JPRB 
      profiles_ad (i_proma) % s2m % t = 0.0_JPRB 
      profiles_ad (i_proma) % s2m % u = 0.0_JPRB 
      profiles_ad (i_proma) % s2m % v = 0.0_JPRB 
         
      profiles_ad (i_proma) % skin % surftype   = -1 
      profiles_ad (i_proma) % skin % t          = 0.0_JPRB 
      profiles_ad (i_proma) % skin % fastem (:) = 0.0_JPRB 

      profiles_ad (i_proma) % ozone_data = .false.    
      profiles_ad (i_proma) % co2_data   = .false.
      profiles_ad (i_proma) % clw_data   = .false.
      profiles_ad (i_proma) % zenangle   = -1
      profiles_ad (i_proma) % azangle    = -1
      profiles_ad (i_proma) % ctp        = 0.0_JPRB 
      profiles_ad (i_proma) % cfraction  = 0.0_JPRB     
   enddo

   radiance_ad % overcast    = 0.0_JPRB
   radiance_ad % clear_out   = 0.0_JPRB
   radiance_ad % out         = 0.0_JPRB
   radiance_ad % out_clear   = 0.0_JPRB
   radiance_ad % total_out   = 0.0_JPRB
   radiance_ad % clear       = 0.0_JPRB
   radiance_ad % cloudy      = 0.0_JPRB
   radiance_ad % total       = 0.0_JPRB
   radiance_ad % bt          = radiance_tl % bt
   radiance_ad % out         = 0.0_JPRB
   radiance_ad % bt_clear    = 0.0_JPRB
   radiance_ad % upclear     = 0.0_JPRB
   radiance_ad % dnclear     = 0.0_JPRB
   radiance_ad % reflclear   = 0.0_JPRB
   radiance_ad % downcld     = 0.0_JPRB
   
   radiance_fw % overcast    = 0.0_JPRB
   radiance_fw % clear_out   = 0.0_JPRB
   radiance_fw % out         = 0.0_JPRB
   radiance_fw % out_clear   = 0.0_JPRB
   radiance_fw % total_out   = 0.0_JPRB
   radiance_fw % clear       = 0.0_JPRB
   radiance_fw % cloudy      = 0.0_JPRB
   radiance_fw % total       = 0.0_JPRB
   radiance_fw % bt          = 0.0_JPRB
   radiance_fw % bt_clear    = 0.0_JPRB
   radiance_fw % upclear     = 0.0_JPRB
   radiance_fw % dnclear     = 0.0_JPRB
   radiance_fw % reflclear   = 0.0_JPRB
   radiance_fw % downcld     = 0.0_JPRB

   emissivity_ad (1:nchannels) = 0.0_JPRB 
   calcemiss     (1:nchannels) = emissivity_fw (1:nchannels) < 0.01_JPRB

   errorstatus = errorstatus_success
       
   call rttov_scatt_ad (errorstatus,        &! out
                      & kflevg,             &! in
                      & coef_rttov%nlevels, &! in
                      & nfrequencies,   &! in
                      & nchannels,      &! in
                      & nbtout,         &! in
                      & kproma,         &! in
                      & polarisations,  &! in
                      & channels,       &! in
                      & frequencies,    &! in
                      & lprofiles,      &! in
                      & lsprofiles,     &! in
                      & profiles_fw,    &! inout  
                      & cld_profiles_fw,&! in
                      & coef_rttov,     &! in
                      & coef_scatt,     &! in
                      & calcemiss,      &! in
                      & emissivity_fw,  &! inout
                      & profiles_ad,    &! in
                      & cld_profiles_ad,&! in
                      & emissivity_ad,  &! inout
                      & radiance_fw,    &! inout
                      & radiance_ad )        ! inout 
   
   If ( any( errorstatus(:) == errorstatus_fatal ) ) Then
       Do i_proma = 1, kproma
          If ( errorstatus (i_proma) == errorstatus_fatal ) Then
             write (NULERR, * ) 'rttov_scatt_ad error for profile', i_proma
          End If
       End Do
       Stop
   End If

 !* 2nd scalar product
   zdelta2 = 0.0_JPRB
   
   do i_proma = 1, kproma
      do i_lev = 1, kflevg
         zdelta2 = zdelta2 &
             &  + cld_profiles_tl (i_proma) % p    (i_lev) * cld_profiles_ad (i_proma) % p    (i_lev) &
             &  + cld_profiles_tl (i_proma) % t    (i_lev) * cld_profiles_ad (i_proma) % t    (i_lev) &
             &  + cld_profiles_tl (i_proma) % q    (i_lev) * cld_profiles_ad (i_proma) % q    (i_lev) & 
             &  + cld_profiles_tl (i_proma) % cc   (i_lev) * cld_profiles_ad (i_proma) % cc   (i_lev) &
             &  + cld_profiles_tl (i_proma) % clw  (i_lev) * cld_profiles_ad (i_proma) % clw  (i_lev) &
             &  + cld_profiles_tl (i_proma) % ciw  (i_lev) * cld_profiles_ad (i_proma) % ciw  (i_lev) &
             &  + cld_profiles_tl (i_proma) % rain (i_lev) * cld_profiles_ad (i_proma) % rain (i_lev) &
             &  + cld_profiles_tl (i_proma) % sp   (i_lev) * cld_profiles_ad (i_proma) % sp   (i_lev) 
      enddo
      
      do i_lev = 1, kflevg + 1
         zdelta2 = zdelta2 &
             &  + cld_profiles_tl (i_proma) % ph   (i_lev) * cld_profiles_ad (i_proma) % ph   (i_lev)
      enddo
     
      do i_lev = 1, coef_rttov % nlevels 
         zdelta2 = zdelta2 & 
             &  + profiles_tl (i_proma) % p   (i_lev) * profiles_ad (i_proma) % p   (i_lev) &
             &  + profiles_tl (i_proma) % t   (i_lev) * profiles_ad (i_proma) % t   (i_lev) &
             &  + profiles_tl (i_proma) % q   (i_lev) * profiles_ad (i_proma) % q   (i_lev) &  
             &  + profiles_tl (i_proma) % clw (i_lev) * profiles_ad (i_proma) % clw (i_lev) &
             &  + profiles_tl (i_proma) % o3  (i_lev) * profiles_ad (i_proma) % o3  (i_lev)
      enddo
                 
      zdelta2 = zdelta2 + profiles_tl (i_proma) % s2m % p * profiles_ad (i_proma) % s2m % p
      zdelta2 = zdelta2 + profiles_tl (i_proma) % s2m % q * profiles_ad (i_proma) % s2m % q
      zdelta2 = zdelta2 + profiles_tl (i_proma) % s2m % o * profiles_ad (i_proma) % s2m % o
      zdelta2 = zdelta2 + profiles_tl (i_proma) % s2m % t * profiles_ad (i_proma) % s2m % t
      zdelta2 = zdelta2 + profiles_tl (i_proma) % s2m % u * profiles_ad (i_proma) % s2m % u
      zdelta2 = zdelta2 + profiles_tl (i_proma) % s2m % v * profiles_ad (i_proma) % s2m % v
      
      zdelta2 = zdelta2 + profiles_tl (i_proma) % skin % t * profiles_ad (i_proma) % skin % t  
      
      do i_fast = 1, fastem_sp     
         zdelta2 = zdelta2 + profiles_tl (i_proma) % skin % fastem (i_fast) * profiles_ad (i_proma) % skin % fastem (i_fast)
      enddo         
      
      zdelta2 = zdelta2 + profiles_tl (i_proma) % ctp        * profiles_ad (i_proma) % ctp      
      zdelta2 = zdelta2 + profiles_tl (i_proma) % cfraction  * profiles_ad (i_proma) % cfraction
      
      do i_chan = 1, nchannels
         zdelta2 = zdelta2 + emissivity_tl (i_chan) * emissivity_ad (i_chan)
      enddo
   enddo 

   if (zdelta1 == 0.0_JPRB) then
     zz = 1.0_JPRB
   else
     zz = zdelta1
   endif
   zz = abs(real(real(zdelta1,jpks)-real(zdelta2,jpks),jpks)/epsilon(zz)/zz)
   
   write (NULERR,*) 'RTTOV_SCATTAD_TEST: ', zdelta1, zdelta2, zz
    
   if (lhook) call dr_hook ('RTTOV_SCATTAD_TEST',1,zhook_handle)
    
End subroutine rttov_scattad_test

!*******
 
