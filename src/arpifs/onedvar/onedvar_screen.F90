!**** 1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Screening of observations prior to 1DVar retrieval.

!     Modifications:
!
!     A. Geer     4-Apr-2006   New bitwise failure codes (ifail)

subroutine onedvar_screen (  &        
 &      kstart, kend, knumb, kproma, &
 &      k1d_x, k1d_y, k1d_z, &
 &      ksat_obs   , &   ! in:  2-d satellite ID
 &      kfov_obs   , &   ! in:  2-d IFOV number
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
      
use paronedvar, only: nchan_obs, npred_bias, rt_min, rt_max, rq_min, rq_max
use yomonedvar, only: rlimit_dep, rlimit_lat, rlimit_sf
      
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
integer (kind=jpim), intent   ( in), dimension (kproma)       ::   ksat_obs, kfov_obs
integer (kind=jpim), intent   ( in), dimension (nchan_obs)    ::   kchan_act 
integer (kind=jpim), intent   (out)                           ::   knprof_act
integer (kind=jpim), intent   (out), dimension (kproma)       ::   kprof_act
integer (kind=jpim), intent (inout), dimension (kproma)       ::   kid_dv

!* LOCAL
real (kind=jprb), dimension (knumb,k1d_x) :: z1d_x 
real (kind=jprb), dimension (knumb,k1d_y) :: z1d_y
real (kind=jprb), dimension (knumb,k1d_z) :: z1d_x_xt 

real (kind=jprb), dimension (npred_bias) :: zbias_pred

real    (kind=jprb) :: zrwp, zswp
integer (kind=jpim) :: i_prof, i_chan, i_lev, iy, jy
logical :: ll_prof1 (kend), ll_prof2 (kend)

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

!* Exclude profiles with no significant rain or cloud
call onedvar_fstscrn(kstart,kend,kproma,ptb_obs,ll_prof1,ll_prof2)

do i_prof = kstart, kend
 
   if (.not. (ll_prof1(i_prof) .or. ll_prof2(i_prof))) kid_dv(i_prof) = ibset(kid_dv(i_prof), 1)
 
   do i_chan = 1, nchan_obs
      if (ptb_obs   (i_prof,i_chan) <  50.0_JPRB .or. ptb_obs  (i_prof,i_chan) > 350.0_JPRB .or. &
       &  pland_sea (i_prof)        /=  0.0_JPRB .or. psea_ice (i_prof)        /=  0.0_JPRB .or. &
       &  pt_sfc    (i_prof)        < 275.0_JPRB                                            .or. &     
       &  abs (pslat_obs (i_prof)) > rlimit_lat) kid_dv (i_prof) = ibset (kid_dv (i_prof), 2)
   enddo
   
   ph_fg (i_prof,1:nflevg+1) = vbh (0:nflevg) * p_sfc (i_prof) + vah (0:nflevg)
      
   do i_lev = 1, nflevg
      p_fg (i_prof,i_lev) = 0.5 * (ph_fg (i_prof,i_lev+1) + ph_fg (i_prof,i_lev))
      ptcwv_fg (i_prof) = ptcwv_fg (i_prof) + pq (i_prof,i_lev) &
         &              * (ph_fg (i_prof,i_lev+1) - ph_fg (i_prof,i_lev)) / rg
        
      if (pt (i_prof,i_lev) < rt_min) kid_dv (i_prof) = ibset(kid_dv (i_prof), 3)
      if (pt (i_prof,i_lev) > rt_max) kid_dv (i_prof) = ibset(kid_dv (i_prof), 3)
      if (pq (i_prof,i_lev) < rq_min) kid_dv (i_prof) = ibset(kid_dv (i_prof), 3)
      if (pq (i_prof,i_lev) > rq_max) kid_dv (i_prof) = ibset(kid_dv (i_prof), 3)
   enddo
           
   if (kid_dv (i_prof) == 0) then          
      z1d_x    (knumb,         1:  nflevg) = pt        (i_prof,1:nflevg)
      z1d_x    (knumb,  nflevg+1:2*nflevg) = pq        (i_prof,1:nflevg)
      z1d_x    (knumb,         2*nflevg+1) = pu_10m    (i_prof)
      z1d_x    (knumb,         2*nflevg+2) = pv_10m    (i_prof)
       
      z1d_x_xt (knumb,         1:  nflevg) = pten_t    (i_prof,1:nflevg)
      z1d_x_xt (knumb,  nflevg+1:2*nflevg) = pten_q    (i_prof,1:nflevg)
      z1d_x_xt (knumb,7*nflevg+1         ) = pt_2m     (i_prof)
      z1d_x_xt (knumb,7*nflevg+2         ) = pq_2m     (i_prof)
      z1d_x_xt (knumb,7*nflevg+3         ) = ptd_2m    (i_prof)
      z1d_x_xt (knumb,7*nflevg+4         ) = pu_star   (i_prof)
      z1d_x_xt (knumb,7*nflevg+5         ) = pv_star   (i_prof)
      z1d_x_xt (knumb,7*nflevg+6         ) = psh_sfc   (i_prof)
      z1d_x_xt (knumb,7*nflevg+7         ) = plh_sfc   (i_prof)
      z1d_x_xt (knumb,7*nflevg+8         ) = pland_sea (i_prof)
      z1d_x_xt (knumb,7*nflevg+9         ) = p_sfc     (i_prof)
      z1d_x_xt (knumb,7*nflevg+10        ) = pt_sfc    (i_prof)
      
!* FG-TB 
      call onedvar_obsop (knumb, k1d_x, k1d_y, k1d_z, z1d_x, z1d_x_xt, z1d_y)

!* Background precip fluxes / cloud water/ice/coverage
      prr_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,2*nflevg+1:3*nflevg)
      prs_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,3*nflevg+1:4*nflevg) 
      prl_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,4*nflevg+1:5*nflevg)
      pri_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,5*nflevg+1:6*nflevg)
      prc_fg (i_prof,1:nflevg) = z1d_x_xt (knumb,6*nflevg+1:7*nflevg)
    
      prst_fg (i_prof) = z1d_x_xt (knumb,7*nflevg+11)
      prco_fg (i_prof) = z1d_x_xt (knumb,7*nflevg+12)
      
!* TB-Bias
      zbias_pred (1) = ptcwv_fg (i_prof)                                                            ! FG TCWV
      zbias_pred (2) = sqrt (pu_10m (i_prof) * pu_10m (i_prof) + pv_10m (i_prof) * pv_10m (i_prof)) ! FG SWS
      zbias_pred (3) = (pt_sfc (i_prof) - 273.2) * 6.0 * (prst_fg (i_prof) + prco_fg (i_prof))      ! FG rain column

      call onedvar_get_bias (ksat_obs (i_prof), kfov_obs (i_prof), zbias_pred, ptb_bi (i_prof,1:nchan_obs))    
      
!* Screening excessive snow
      zrwp = 0.0_jprb
      zswp = 0.0_jprb
      
      do i_lev = 1, nflevg
         zrwp = zrwp + prr_fg (i_prof,i_lev) * (ph_fg (i_prof,i_lev+1) - ph_fg (i_prof,i_lev))
         zswp = zswp + prs_fg (i_prof,i_lev) * (ph_fg (i_prof,i_lev+1) - ph_fg (i_prof,i_lev))
      enddo
      if (zswp >= rlimit_sf * zrwp) kid_dv (i_prof) = ibset (kid_dv (i_prof), 14)
      
!* Screening excessive dTB FG
      do jy = 1, k1d_y
         iy = kchan_act (jy)
         ptb_fg (i_prof,iy) = z1d_y (knumb,jy)
         if (abs (ptb_obs (i_prof,iy) - ptb_bi (i_prof,iy) - &
        &    ptb_fg  (i_prof,iy)) > rlimit_dep) &
        &        kid_dv (i_prof) = ibset (kid_dv (i_prof), 4)
      enddo

      if (kid_dv (i_prof) == 0) then
        knprof_act = knprof_act + 1
        kprof_act (knprof_act) = i_prof     
      endif

   endif

enddo

if (lhook) call dr_hook ('ONEDVAR_SCREEN',1,zhook_handle)
end subroutine onedvar_screen
