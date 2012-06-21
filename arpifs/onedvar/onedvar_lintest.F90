subroutine onedvar_lintest (k1d_x, k1d_y, k1d_z, knumb, &
                     &      pt         , &   ! in:  3-d temperature
                     &      pq         , &   ! in:  3-d spec. humidity
                     &      pten_t     , &   ! in:  3-d temperature tendency 
                     &      pten_q     , &   ! in:  3-d spec. humidity tendency         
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
                     &      pt_an      , &   ! in:  3-d analysis temperature
                     &      pq_an      , &   ! in:  3-d analysis spec. humidity
                     &      prr_an     , &   ! in:  3-d analysis rain flux
                     &      prs_an     , &   ! in:  3-d analysis snow flux
                     &      prl_an     , &   ! in:  3-d analysis cloud water mix. ratio
                     &      pri_an     , &   ! in:  3-d analysis cloud ice mix. ratio
                     &      prc_an     , &   ! in:  3-d analysis cloud cover
                     &      p1d_y_lin )      ! out: 2-d linearity test
     
!**** 1D-Var linearity test in clouds/precipitation for SSM/I radiances
!     P. Bauer    May 2005

!     Runs TL vs. finite differences for testing observation operator linearity

!     ONEDVAR_LINTEST is called from ONEDVAR_RAINTB

!     Modifications:
!

!**** MODULES

!* KIND     
use parkind1     , only: jpim, jprb
use yomhook      , only: lhook,   dr_hook

!* IFS
use yomdim       , only: nflevg 

implicit none 

!**** VARIABLES
!* IN/OUTPUT
integer (kind=jpim), intent (in) :: k1d_x, k1d_y, k1d_z, knumb

real (kind=jprb), intent (in), dimension (nflevg) :: pt       , &
                                                  &  pq       , &
                                                  &  pten_t   , &
                                                  &  pten_q   
         
real (kind=jprb), intent (in)                     :: pt_2m    , &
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
                                                   & pt_sfc
 
real (kind=jprb), intent (in), dimension (nflevg) :: pt_an    , &
                                                  &  pq_an    , &
                                                  &  prr_an   , &
                                                  &  prs_an   , &
                                                  &  prl_an   , &
                                                  &  pri_an   , &
                                                  &  prc_an    
 
real (kind=jprb), intent (out), dimension (k1d_y) :: p1d_y_lin 

!* OTHER
real (kind=jprb), dimension (k1d_x)       :: z1d_x_fg   , z1d_x_fd   , z1d_x_tl, z1d_x_an    
real (kind=jprb), dimension (k1d_y)       :: z1d_y_fg   , z1d_y_fd   , z1d_y_tl    

real (kind=jprb), dimension (k1d_z)       :: z1d_x_xt_fg, z1d_x_xt_fd, z1d_x_xt_tl, z1d_x_xt_an   
              
real (kind=jprb), dimension (knumb,k1d_x) :: zz1d_x   , zz1d_x_tl
real (kind=jprb), dimension (knumb,k1d_y) :: zz1d_y   , zz1d_y_tl
real (kind=jprb), dimension (knumb,k1d_z) :: zz1d_x_xt, zz1d_x_xt_tl

real (kind=jprb) :: zhook_handle

#include "onedvar_obsop.intfb.h"
#include "onedvar_obsop_tl.intfb.h"

if (lhook) call dr_hook ('ONEDVAR_LINTEST',0,zhook_handle)

!* Initialize
z1d_x_an    (:) = 0.0_JPRB
z1d_x_xt_an (:) = 0.0_JPRB
z1d_x_an    (         1:  nflevg) = pt_an  (1:nflevg) 
z1d_x_an    (  nflevg+1:2*nflevg) = pq_an  (1:nflevg) 
z1d_x_xt_an (2*nflevg+1:3*nflevg) = prr_an (1:nflevg)
z1d_x_xt_an (3*nflevg+1:4*nflevg) = prs_an (1:nflevg)
z1d_x_xt_an (4*nflevg+1:5*nflevg) = prl_an (1:nflevg)
z1d_x_xt_an (5*nflevg+1:6*nflevg) = pri_an (1:nflevg)
z1d_x_xt_an (6*nflevg+1:7*nflevg) = prc_an (1:nflevg)

z1d_x_fg    (:) = 0.0_JPRB
z1d_y_fg    (:) = 0.0_JPRB
z1d_x_xt_fg (:) = 0.0_JPRB

!** FG
zz1d_x    (:,:) = 0.0_JPRB
zz1d_y    (:,:) = 0.0_JPRB
zz1d_x_xt (:,:) = 0.0_JPRB

zz1d_x    (knumb,         1:  nflevg) = pt     (1:nflevg) 
zz1d_x    (knumb,  nflevg+1:2*nflevg) = pq     (1:nflevg) 
  
zz1d_x_xt (knumb,         1:  nflevg) = pten_t (1:nflevg)
zz1d_x_xt (knumb,  nflevg+1:2*nflevg) = pten_q (1:nflevg)
zz1d_x_xt (knumb,7*nflevg+1         ) = pt_2m     
zz1d_x_xt (knumb,7*nflevg+2         ) = pq_2m     
zz1d_x_xt (knumb,7*nflevg+3         ) = ptd_2m    
zz1d_x_xt (knumb,7*nflevg+4         ) = pu_10m    
zz1d_x_xt (knumb,7*nflevg+5         ) = pv_10m    
zz1d_x_xt (knumb,7*nflevg+6         ) = pu_star   
zz1d_x_xt (knumb,7*nflevg+7         ) = pv_star   
zz1d_x_xt (knumb,7*nflevg+8         ) = psh_sfc   
zz1d_x_xt (knumb,7*nflevg+9         ) = plh_sfc   
zz1d_x_xt (knumb,7*nflevg+10        ) = pland_sea 
zz1d_x_xt (knumb,7*nflevg+11        ) = p_sfc     
zz1d_x_xt (knumb,7*nflevg+12        ) = pt_sfc    
      
z1d_x_fg    (:) = zz1d_x    (knumb,:)
z1d_x_xt_fg (:) = zz1d_x_xt (knumb,:)

call onedvar_obsop (knumb, k1d_x, k1d_y, k1d_z, zz1d_x, zz1d_x_xt, zz1d_y)
 
z1d_y_fg    (:) = zz1d_y (knumb,:)
z1d_x_xt_fg (2*nflevg+1 :7*nflevg   ) = zz1d_x_xt (knumb,2*nflevg+1 :7*nflevg   )
z1d_x_xt_fg (7*nflevg+13:7*nflevg+14) = zz1d_x_xt (knumb,7*nflevg+13:7*nflevg+14)

!** TL
zz1d_x_tl    (:,:) = 0.0_JPRB
zz1d_y_tl    (:,:) = 0.0_JPRB
zz1d_x_xt_tl (:,:) = 0.0_JPRB

!* Perturbation
zz1d_x_tl (knumb,       1:  nflevg) = pt_an (1:nflevg) - pt (1:nflevg) 
zz1d_x_tl (knumb,nflevg+1:2*nflevg) = pq_an (1:nflevg) - pq (1:nflevg) 

!* Reset input
zz1d_x    (knumb,:                  ) = z1d_x_fg    (:)
zz1d_y    (:    ,:                  ) = 0.0_JPRB
zz1d_x_xt (knumb,:                  ) = z1d_x_xt_fg (:)
zz1d_x_xt (knumb,2*nflevg+1:7*nflevg) = 0.0_JPRB

call onedvar_obsop_tl (knumb, k1d_x, k1d_y, k1d_z, zz1d_x   , zz1d_x_xt   , zz1d_y,  &
                                        &  zz1d_x_tl, zz1d_x_xt_tl, zz1d_y_tl)

z1d_x_tl    (:) = zz1d_x_tl    (knumb,:)
z1d_y_tl    (:) = zz1d_y_tl    (knumb,:)
z1d_x_xt_tl (:) = zz1d_x_xt_tl (knumb,:)

!** FD
p1d_y_lin (:) = 1.0E+10_JPRB

zz1d_x    (knumb,       1:  nflevg) = pt (1:nflevg) + (pt_an (1:nflevg) - pt (1:nflevg)) 
zz1d_x    (knumb,nflevg+1:2*nflevg) = pq (1:nflevg) + (pq_an (1:nflevg) - pq (1:nflevg)) 
      
zz1d_x_xt (knumb,:                  ) = z1d_x_xt_fg (:)
zz1d_x_xt (knumb,2*nflevg+1:7*nflevg) = 0.0_JPRB
zz1d_y    (:    ,:                  ) = 0.0_JPRB

call onedvar_obsop (knumb, k1d_x, k1d_y, k1d_z, zz1d_x, zz1d_x_xt, zz1d_y)
      
z1d_x_fd    (:) = zz1d_x    (knumb,:)
z1d_y_fd    (:) = zz1d_y    (knumb,:)
z1d_x_xt_fd (:) = zz1d_x_xt (knumb,:)
   
where (z1d_y_tl (:) /= 0.0_JPRB) p1d_y_lin (:) = (z1d_y_fd (:) - z1d_y_fg (:)) / z1d_y_tl (:)
      
if (lhook) call dr_hook ('ONEDVAR_LINTEST',1,zhook_handle)

end subroutine onedvar_lintest

