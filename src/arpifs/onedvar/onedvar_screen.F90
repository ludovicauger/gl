subroutine onedvar_screen (  &       
 &      kstart, kend, knumb, kproma, &
 &      k1d_x, k1d_y, k1d_z, &
 &      pt         , &   ! in:  3-d temperature
 &      pq         , &   ! in:  3-d spec. humidity
 &      pten_t     , &   ! in:  3-d temperature tendency 
 &      pten_q     , &   ! in:  3-d spec. humidity tendency         
 &      prain      , &   ! in:  3-d liquid precipitation
 &      psnow      , &   ! in:  3-d solid precipitation                  
 &      pt_2m      , &   ! in:  2-d temperature @ 2m
 &      pq_2m      , &   ! in:  2-d spec. humidity @ 2m
 &      ptd_2m     , &   ! in:  2-d dew-point temperature @ 2m
 &      pu_star    , &   ! in:  2-d wind stress, u
 &      pv_star    , &   ! in:  2-d wind stress, v                             
 &      pu_10m     , &   ! in:  2-d wind speed, u @ 10m
 &      pv_10m     , &   ! in:  2-d wind speed, v @ 10m
 &      psh_sfc    , &   ! in:  2-d sensible heat flux @ sfc
 &      plh_sfc    , &   ! in:  2-d latent heat flux @ sfc
 &      psea_ice   , &   ! in:  2-d sea-ice matrix
 &      pland_sea  , &   ! in:  2-d land-sea matrix
 &      p_sfc      , &   ! in:  2-d pressure @ sfc
 &      pt_sfc     , &   ! in:  2-d skin temperature @ sfc   
! Observations:
 &      ptb_obs    , &   ! in:  3-d radiance   
 &      pslat_obs  , &   ! in:  2-d sin latitude
 &      p_fg       , &   
 &      ph_fg      , &   
 &      prr_fg     , &  
 &      prs_fg     , &  
 &      prl_fg     , &  
 &      pri_fg     , &  
 &      prc_fg     , &  
 &      prst_fg    , &
 &      prco_fg    , &
 &      ptcwv_fg   , &
 &      ptb_bi     , &
 &      ptb_fg     , &
 &      kchan_act  , &
 &      knprof_act , &
 &      kprof_act  , &
 &      kid_dv)
 
!**** MODULES

!* KIND     
use parkind1     , only: jpim, jprb
use yomhook      , only: lhook, dr_hook

!* IFS
use yomdim       , only: nflevg  
use yomgem       , only: vah, vbh
use yomcst       , only: rg
      
use paronedvar, only: nchan_obs, rt_min, rt_max, rq_min, rq_max
use yomonedvar, only: rlimit_dtb, rlimit_dep, rlimit_lat
      
implicit none                         

!**** VARIABLES
!* IN/OUTPUT
integer (kind=jpim), intent (in) :: kstart, kend, knumb, kproma, k1d_x, k1d_y, k1d_z
real (kind=jprb), intent (inout), dimension (kproma,nflevg)  ::    pt       , &
                                                                &  pq      
real (kind=jprb), intent (in)   , dimension (kproma,nflevg)  ::    pten_t   , &
                                                                &  pten_q   , &
                                                                &  prain    , &
                                                                &  psnow
         
real (kind=jprb), intent (in), dimension (kproma)            ::    pt_2m    , &
                                                                 & pq_2m    , &
                                                                 & ptd_2m   , &
                                                                 & pu_star  , &
                                                                 & pv_star  , &
                                                                 & pu_10m   , &
                                                                 & pv_10m   , &
                                                                 & psh_sfc  , &
                                                                 & plh_sfc  , &
                                                                 & psea_ice , &
                                                                 & pland_sea, &
                                                                 & p_sfc    , &
                                                                 & pt_sfc   , &
                                                                 & pslat_obs
  
real (kind=jprb), intent (in), dimension (kproma,nchan_obs)   ::   ptb_obs

real (kind=jprb), intent (out), dimension (kproma,nflevg)     ::   p_fg       , &
                                                                 & prr_fg     , &  
                                                                 & prs_fg     , &  
                                                                 & prl_fg     , &  
                                                                 & pri_fg     , &  
                                                                 & prc_fg    
real (kind=jprb), intent (out), dimension (kproma,nflevg+1)   ::   ph_fg        
real (kind=jprb), intent (out), dimension (kproma)            ::   ptcwv_fg   , &
                                                                 & prst_fg    , &
                                                                 & prco_fg  
real (kind=jprb), intent (out), dimension (kproma,nchan_obs)  ::   ptb_bi     , &
                                                                 & ptb_fg    
integer (kind=jpim), intent   ( in), dimension (nchan_obs)    ::   kchan_act 
integer (kind=jpim), intent   (out)                           ::   knprof_act
integer (kind=jpim), intent   (out), dimension (kproma)       ::   kprof_act
integer (kind=jpim), intent (inout), dimension (kproma)       ::   kid_dv

!* LOCAL
real (kind=jprb), dimension (knumb,k1d_x) :: z1d_x 
real (kind=jprb), dimension (knumb,k1d_y) :: z1d_y
real (kind=jprb), dimension (knumb,k1d_z) :: z1d_x_xt 

integer (kind=jpim) :: i_prof, i_chan, i_lev, iy, jy
logical :: ll_prof1, ll_prof2, ll_prof3(kend), ll_prof4(kend), ll_prof5

real (kind=jprb) :: zhook_handle

!* INTERFACES
#include "onedvar_get_bias.intfb.h"
#include "onedvar_obsop.intfb.h"
#include "onedvar_fstscrn.intfb.h"

if (lhook) call dr_hook ('ONEDVAR_SCREEN',0,zhook_handle)

!* Initialize output
p_fg    (:,:) = 0.0_JPRB
ph_fg   (:,:) = 0.0_JPRB
prr_fg  (:,:) = 0.0_JPRB
prs_fg  (:,:) = 0.0_JPRB 
prl_fg  (:,:) = 0.0_JPRB
pri_fg  (:,:) = 0.0_JPRB
prc_fg  (:,:) = 0.0_JPRB
    
prst_fg  (:) = 0.0_JPRB
prco_fg  (:) = 0.0_JPRB
ptcwv_fg (:) = 0.0_JPRB

ptb_bi (:,:) = 0.0_JPRB
ptb_fg (:,:) = 0.0_JPRB

knprof_act    = 0
kprof_act (:) = 0

!* Loop over active profiles

call onedvar_fstscrn(kstart,kend,kproma,ptb_obs,ll_prof3,ll_prof4)

do i_prof = kstart, kend
   ll_prof1 = .true.
   ll_prof2 = .true.
!  ll_prof3 = .false.
!  ll_prof4 = .false.
   ll_prof5 = .true.
 
   do i_chan = 1, nchan_obs
      if (ptb_obs   (i_prof,i_chan) <  50.0_JPRB .or. ptb_obs  (i_prof,i_chan) > 350.0_JPRB .or. &
       &  pland_sea (i_prof)        /=  0.0_JPRB .or. psea_ice (i_prof)        /=  0.0_JPRB .or. &
       &  pt_sfc    (i_prof)        < 275.0_JPRB                                            .or. &     
       &  pt_sfc    (i_prof)       < 275.0_JPRB .or. &
       &  abs (pslat_obs (i_prof)) > rlimit_lat) ll_prof1 = .false.
   enddo
   
   ph_fg (i_prof,1:nflevg+1) = vbh (0:nflevg) * p_sfc (i_prof) + vah (0:nflevg)
      
   do i_lev = 1, nflevg
      p_fg (i_prof,i_lev) = 0.5 * (ph_fg (i_prof,i_lev+1) + ph_fg (i_prof,i_lev))
      ptcwv_fg (i_prof) = ptcwv_fg (i_prof) + pq (i_prof,i_lev) &
         &              * (ph_fg (i_prof,i_lev+1) - ph_fg (i_prof,i_lev)) / rg
        
      if (pt (i_prof,i_lev) < rt_min) ll_prof2 = .false.
      if (pt (i_prof,i_lev) > rt_max) ll_prof2 = .false.
      if (pq (i_prof,i_lev) < rq_min) ll_prof2 = .false.
      if (pq (i_prof,i_lev) > rq_max) ll_prof2 = .false.
   enddo
   
!  zlwp = 0.0_JPRB
!  if (ptb_obs (i_prof,3) < 280.0_jprb .and. ptb_obs (i_prof,4) < 280.0_jprb) &
!  &   zlwp = 4.2993 + 0.399635 * log(280.0 - ptb_obs (i_prof,3)) - 1.406920 * log(280.0 - ptb_obs (i_prof,4))
!  if (zlwp > 0.01) ll_prof3 = .true.

!  if (ptb_obs (i_prof,nchan_obs-3) - ptb_obs (i_prof,nchan_obs-2) < rlimit_dtb) ll_prof4 = .true.  
   
!  if (ll_prof1 .and. ll_prof2 .and. (ll_prof3 .or. ll_prof4)) then          
   if (ll_prof1 .and. ll_prof2 .and. (ll_prof3(i_prof) .or. ll_prof4(i_prof))) then          
      z1d_x    (knumb,         1:  nflevg) = pt        (i_prof,1:nflevg)
      z1d_x    (knumb,  nflevg+1:2*nflevg) = pq        (i_prof,1:nflevg)
  
      z1d_x_xt (knumb,         1:  nflevg) = pten_t    (i_prof,1:nflevg)
      z1d_x_xt (knumb,  nflevg+1:2*nflevg) = pten_q    (i_prof,1:nflevg)
      z1d_x_xt (knumb,7*nflevg+1         ) = pt_2m     (i_prof)
      z1d_x_xt (knumb,7*nflevg+2         ) = pq_2m     (i_prof)
      z1d_x_xt (knumb,7*nflevg+3         ) = ptd_2m    (i_prof)
      z1d_x_xt (knumb,7*nflevg+4         ) = pu_10m    (i_prof)
      z1d_x_xt (knumb,7*nflevg+5         ) = pv_10m    (i_prof)
      z1d_x_xt (knumb,7*nflevg+6         ) = pu_star   (i_prof)
      z1d_x_xt (knumb,7*nflevg+7         ) = pv_star   (i_prof)
      z1d_x_xt (knumb,7*nflevg+8         ) = psh_sfc   (i_prof)
      z1d_x_xt (knumb,7*nflevg+9         ) = plh_sfc   (i_prof)
      z1d_x_xt (knumb,7*nflevg+10        ) = pland_sea (i_prof)
      z1d_x_xt (knumb,7*nflevg+11        ) = p_sfc     (i_prof)
      z1d_x_xt (knumb,7*nflevg+12        ) = pt_sfc    (i_prof)
                         
!* TB-Bias 
      call onedvar_get_bias (ptcwv_fg (i_prof), ptb_bi (i_prof,1:nchan_obs))    
      
!* FG-TB 
      call onedvar_obsop (knumb, k1d_x, k1d_y, k1d_z, z1d_x, z1d_x_xt, z1d_y)

!* Background precip fluxes / cloud water/ice/coverage
      prr_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,2*nflevg+1:3*nflevg)
      prs_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,3*nflevg+1:4*nflevg) 
      prl_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,4*nflevg+1:5*nflevg)
      pri_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,5*nflevg+1:6*nflevg)
      prc_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,6*nflevg+1:7*nflevg)
    
      prst_fg (i_prof) = z1d_x_xt (knumb,7*nflevg+13)
      prco_fg (i_prof) = z1d_x_xt (knumb,7*nflevg+14)

!* Screening checks
      do jy = 1, k1d_y
         iy = kchan_act (jy)
         ptb_fg (i_prof,iy) = z1d_y (knumb,jy)
         if (abs (ptb_obs (i_prof,iy) - ptb_bi (i_prof,iy) &
        &       - ptb_fg  (i_prof,iy)) > rlimit_dep) ll_prof5 = .false.
      enddo

      if (ll_prof5) then
          knprof_act = knprof_act + 1
          kprof_act (knprof_act) = i_prof                    
      endif
   endif
   if (.not. ll_prof1) kid_dv (i_prof) = 1
   if (.not. ll_prof2) kid_dv (i_prof) = 2
   if (.not. ll_prof3(i_prof)) kid_dv (i_prof) = 3
   if (.not. ll_prof4(i_prof)) kid_dv (i_prof) = 4
   if (.not. ll_prof5) kid_dv (i_prof) = 5
enddo

if (lhook) call dr_hook ('ONEDVAR_SCREEN',1,zhook_handle)
end subroutine onedvar_screen
