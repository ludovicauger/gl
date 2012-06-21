subroutine onedvar_raintb ( &        
! Model physics:
 &      kstart, kend, &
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
 &      pu_10m_fg  , &   ! in:  2-d wind speed, u @ 10m, FG
 &      pv_10m_fg  , &   ! in:  2-d wind speed, v @ 10m, FG
 &      psh_sfc    , &   ! in:  2-d sensible heat flux @ sfc
 &      plh_sfc    , &   ! in:  2-d latent heat flux @ sfc
 &      psea_ice   , &   ! in:  2-d sea-ice matrix
 &      pland_sea  , &   ! in:  2-d land-sea matrix
 &      p_sfc      , &   ! in:  2-d pressure @ sfc
 &      pt_sfc     , &   ! in:  2-d skin temperature @ sfc   
! Observations:
 &      ptb_obs    , &   ! in:  3-d radiance      
 &      pslat_obs  , &   ! in:  2-d sin latitude
 &      pclon_obs  , &   ! in:  2-d cos longitude
 &      pslon_obs  , &   ! in:  2-d sin longitude
 &      ksat_obs   , &   ! in:  2-d satellite ID
 &      kfov_obs   , &   ! in:  2-d IFOV number  
 &      pzen_obs   , &   ! in:  2-d zenith angle
! Retrievals:
 &      kid_dv     , &   ! out: q/c indicator (0 = OK)                        
 &      kit_dv     , &   ! out: no. of iterations    
 &      p_fg       , &   ! out: 3-d pressure
 &      pt_an      , &   ! out: 3-d temperature
 &      pq_an      , &   ! out: 3-d spec. humidity
 &      prr_fg     , &   ! out: 3-d rain, FG
 &      prs_fg     , &   ! out: 3-d snow, FG
 &      prl_fg     , &   ! out: 3-d cloud water, FG
 &      pri_fg     , &   ! out: 3-d cloud ice, FG
 &      prc_fg     , &   ! out: 3-d cloud cover, FG
 &      prr_an     , &   ! out: 3-d rain, AN
 &      prs_an     , &   ! out: 3-d snow, AN
 &      prl_an     , &   ! out: 3-d cloud water, AN
 &      pri_an     , &   ! out: 3-d cloud ice, AN
 &      prc_an     , &   ! out: 3-d cloud cover, AN
 &      pu_10m_an  , &   ! out: 2-d 10m u wind, AN 
 &      pv_10m_an  , &   ! out: 2-d 10m v wind, AN 
 &      prst_fg    , &   ! out: 2-d strat. precip. @ sfc, FG 
 &      prco_fg    , &   ! out: 2-d conv.  precip. @ sfc, FG 
 &      prst_an    , &   ! out: 2-d strat. precip. @ sfc, AN 
 &      prco_an    , &   ! out: 2-d conv.  precip. @ sfc, AN 
 &      ptcwv_fg   , &   ! out: 2-d total column water vapor, FG
 &      ptcwv_an   , &   ! out: 2-d total column water vapor, AN
 &      ptcwv_fg_er, &   ! out: 2-d total column water vapor error
 &      ptcwv_an_er, &   ! out: 2-d total column water vapor error
 &      ptb_fg     , &   ! out: 3-d radiance, FG
 &      ptb_an     , &   ! out: 3-d radiance, AN
 &      ptb_er     , &   ! out: 3-d radiance, OBS-Err.
 &      ptb_bi     , &   ! out: 3-d radiance, Bias 
 &      ptb_co     )     ! out: 3-d radiance, Jo_1/Jo_n 
 
!**** 1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Activates 1D-Var retrievals of TCWV using SSM/I TB's on gridpoint locations by:
!     1. Selecting active profiles and active channels
!     2. Applying a bias-correction to active channels
!     3. Interpolating background error standard deviations to grid point locations
!     4. Calculating BG-equivalent TB's, initializing cost-function
!     5. Minimizing the cost-function for new humidity variable
!     6. Calculating AN-equivalent TB's, analyzed TCWV and error (by fit)

!     ONEDVAR_RAINTB is called from EC_PHYS

!     -- Summary of 1D-Var failure bitfield --
!
!     (correct as of 1-Apr-2006 A. Geer)
!
!     ifail = 0 => OK; Any bits set = failure
!     ifail = -1 reserved as an initialisation value to indicate coding errors
!
!     Bit(2^n) Meaning
!     0        Observation has no matching grid point (obs space only)
!     1        Obs neither rainy nor cloudy
!     2        Land, latitude, Tb bounds or Tsfc > 275K
!     3        FG T or q profile outside bounds
!     4        FG depar > 50K
!     5        Minimisation increments too big
!     6        Minimisation T profile outside bounds
!     7        Minimisation Q profile outside bounds
!     8        Minimisation wind increment too big
!     9        No iterations on minimisation
!     10       Cost function increased
!     11       Analysed Tbs too far from observed
!     12       Analysis Tb departures much worse than FG
!     13       TCWV increment too big
!     14       Excess frozen precip in column
!     15+      Undefined; should be zero. !     ifail = 0 => OK; Any bits set = failure 
!     ifail = -1 reserved as an initialisation value to indicate coding errors
!
!     Modifications:
!
!     A. Geer     4-Apr-2006   Add 10m wind to control vector; check Tb analysis
!                              departures; new bitwise failure codes (ifail)
!

!**** MODULES
use yomlun       , only: nulerr

!* KIND     
use parkind1     , only: jpim, jprb
use yomhook      , only: lhook,   dr_hook

!* IFS
use yomdim       , only: nflevg, nproma  
use yomcst       , only: rg

!* 1D-VAR
use paronedvar, only: n_max, nchan_obs, n_mode, rt_min, rt_max, rq_min, rq_max
use yomonedvar, only: lerain_anerr, lerain_lintest, nobs_chan, &
                    & robs_err, ran_err, rcor_t, rcor_q, rlimit_inc, rsig_uv10, &
                    & rlimit_an_dep

implicit none                         

!**** VARIABLES
!* IN/OUTPUT
integer (kind=jpim), intent (in) :: kstart, kend
real (kind=jprb), intent (in), dimension (nproma,nflevg)     ::    pt       , &
                                                                &  pq       , &
                                                                &  pten_t   , &
                                                                &  pten_q   , &
                                                                &  prain    , &
                                                                &  psnow
         
real (kind=jprb), intent (in), dimension (nproma)           ::     pt_2m    , &
                                                                 & pq_2m    , &
                                                                 & ptd_2m   , &
                                                                 & pu_star  , &
                                                                 & pv_star  , &
                                                                 & pu_10m_fg , &
                                                                 & pv_10m_fg , &
                                                                 & psh_sfc  , &
                                                                 & plh_sfc  , &
                                                                 & psea_ice , &
                                                                 & pland_sea, &
                                                                 & p_sfc    , &
                                                                 & pt_sfc
  
real (kind=jprb), intent (in), dimension (nproma,nchan_obs)  ::    ptb_obs
real (kind=jprb), intent (in), dimension (nproma)            ::    pslat_obs , &
                                                                 & pslon_obs , & 
                                                                 & pclon_obs , & 
                                                                 & pzen_obs 
   

real (kind=jprb), intent (out), dimension (nproma,nflevg)    ::    pt_an    , &   
                                                                 & pq_an    , &
                                                                 & p_fg     , &
                                                                 & prr_fg   , &   ! out: 3-d rain, FG
                                                                 & prs_fg   , &   ! out: 3-d snow, FG
                                                                 & prl_fg   , &   ! out: 3-d cloud water, FG
                                                                 & pri_fg   , &   ! out: 3-d cloud ice, FG
                                                                 & prc_fg   , &   ! out: 3-d cloud cover, FG
                                                                 & prr_an   , &   ! out: 3-d rain, AN
                                                                 & prs_an   , &   ! out: 3-d snow, AN
                                                                 & prl_an   , &   ! out: 3-d cloud water, AN
                                                                 & pri_an   , &   ! out: 3-d cloud ice, AN
                                                                 & prc_an         ! out: 3-d cloud cover, AN

real (kind=jprb), intent (out), dimension (nproma)           ::    pu_10m_an  , &    ! out: 2-d 10m wind u, AN
                                                                 & pv_10m_an  , &    ! out: 2-d 10m wind v, AN
                                                                 & ptcwv_fg   , &    ! out: 2-d TCWV, FG
                                                                 & ptcwv_an   , &    ! out: 2-d TCWV, AN
                                                                 & ptcwv_fg_er, &    ! out: 2-d TCWV, FG-Error
                                                                 & ptcwv_an_er, &    ! out: 2-d TCWV, FG-Error
                                                                 & prst_fg    , &    ! out: 2-d strat. precip. @ sfc, FG
                                                                 & prco_fg    , &    ! out: 2-d conv.  precip. @ sfc, FG
                                                                 & prst_an    , &    ! out: 2-d strat. precip. @ sfc, AN
                                                                 & prco_an           ! out: 2-d conv.  precip. @ sfc, AN
real (kind=jprb), intent (out), dimension (nproma,nchan_obs) ::    ptb_fg     , &    ! out: 3-d TB, FG
                                                                 & ptb_an     , &    ! out: 3-d TB, AN
                                                                 & ptb_er     , &    ! out: 3-d TB, Error
                                                                 & ptb_bi     , &    ! out: 3-d TB, Bias
                                                                 & ptb_co            ! out: 3-d TB, Cost

integer (kind=jpim), intent (out), dimension (nproma)      :: kid_dv
integer (kind=jpim), intent (out), dimension (nproma)      :: kit_dv
integer (kind=jpim), intent ( in), dimension (nproma)      :: ksat_obs  ,  kfov_obs 
                   
!* OTHER
real (kind=jprb), dimension (nflevg)    :: zsig_t, zsig_q, zdp
real (kind=jprb), dimension (nproma,nflevg+1)  :: zph_fg
real (kind=jprb), dimension (nproma,nflevg)    :: zt, zq

real (kind=jprb) :: zlat_obs_rad, zlon_obs_rad, zeps, zan_dep_growth
real (kind=jprb) :: zxj_s, zxj_e, zdxn_min, zeps_g, zdj_1, zdtb_norm, z1d_tcwv_a, z1d_tcwv_b
real (kind=jprb), dimension (0:n_max) :: zxj_o, zxj_b

real    (kind=jprb), allocatable :: zrz (:), zxn (:), zdj (:)
integer (kind=jpim), allocatable :: iz (:)

integer (kind=jpim) :: i_work, j_work, i_iter, i_simul, i1d_x, i1d_y, i1d_z, i_print
integer (kind=jpim) :: i_prof, j_prof, j_chan, j_lev, i_lev, iy, jy, ix, jx, ixx, info
integer (kind=jpim) :: ichannels, inchan_act, inprof_act, ifail, inumb, iproma, istglo, iopt
integer (kind=jpim) :: ichan_act (nchan_obs), iprof_act (nproma)

logical :: ll_essl, ll_depar
 
!* 1D-VAR   
real (kind=jprb), allocatable, dimension (:)   :: zwork                                      ! for Lapack subroutine
real (kind=jprb), allocatable, dimension (:)   :: z1d_x_fg, z1d_x_an, zz1d_x_fg, z1d_x_sigb  ! control variables
real (kind=jprb), allocatable, dimension (:)   :: z1d_x_xt, z1d_x_xt_an                      ! extra fields
real (kind=jprb), allocatable, dimension (:)   :: z1d_b_eval, zz1d_b_eval                    ! eigenvalues B
real (kind=jprb), allocatable, dimension (:,:) :: zz1d_b, z1d_b, z1d_b_evec, zz1d_b_evec     ! background covariance matrices (B) and (B^-1)

real (kind=jprb), allocatable, dimension (:,:) :: z1d_ht, z1d_hbht, z1d_a_b, z1d_a_o, z1d_a
real (kind=jprb), allocatable, dimension (:)   :: z1d_b_packed                               ! Lower-triangular packed B                                          

real (kind=jprb), allocatable, dimension (:,:) :: zz1d_x, zz1d_y, zz1d_x_xt           
real (kind=jprb), allocatable, dimension (:,:) :: z1d_dj_o, z1d_dj_ox

real (kind=jprb), allocatable, dimension (:,:) :: z1d_r, z1d_r_inv                           ! observation covariance matrices (R) and (R^-1)                                                    
real (kind=jprb), allocatable, dimension (:)   :: z1d_y, z1d_y_an, z1d_y_fg, z1d_y_lin       ! observed radiances [K]

real (kind=jprb) :: zhook_handle

!* Externals
external euclid_1dv, ctonb_1dv, ctcab_1dv

!* INTERFACES
#include "onedvar_screen.intfb.h"
#include "onedvar_obsop.intfb.h"
#include "onedvar_obsop_grad.intfb.h"
#include "onedvar_simul.intfb.h"
#include "onedvar_get_bgsig.intfb.h"
#include "onedvar_lintest.intfb.h"
#include "matrixin.intfb.h"

if (lhook) call dr_hook ('ONEDVAR_RAINTB',0,zhook_handle)

!* START 
ll_essl    = .true.
kit_dv (:) = 0 
kid_dv (:) = 0
i_print    = 0
inumb      = 1
info       = 0
iproma     = nproma
   
!* Set dimensions for x-arrays
i1d_x  = 2 * nflevg + 2
i1d_z  = 7 * nflevg + 12    

ptcwv_an (:) = 0.0_JPRB
    
!* Set active channels
inchan_act    = 0
ichan_act (:) = 0

do j_chan = 1, nchan_obs
   if (nobs_chan (j_chan) /= 0) then
      inchan_act = inchan_act + 1
      ichan_act (inchan_act) = j_chan
   endif
enddo
i1d_y = inchan_act

!* Screening
zt (1:iproma,1:nflevg) = pt (1:iproma,1:nflevg)
zq (1:iproma,1:nflevg) = pq (1:iproma,1:nflevg)

call onedvar_screen (kstart, kend, inumb, iproma, &
 &      i1d_x, i1d_y, i1d_z, &
 &      ksat_obs   , &   ! in:  2-d satellite ID
 &      kfov_obs   , &   ! in:  2-d IFOV number
 &      zt         , &   ! in:  3-d temperature
 &      zq         , &   ! in:  3-d spec. humidity
 &      pten_t     , &   ! in:  3-d temperature tendency 
 &      pten_q     , &   ! in:  3-d spec. humidity tendency         
 &      prain      , &   ! in:  3-d liquid precipitation
 &      psnow      , &   ! in:  3-d solid precipitation                  
 &      pt_2m      , &   ! in:  2-d temperature @ 2m
 &      pq_2m      , &   ! in:  2-d spec. humidity @ 2m
 &      ptd_2m     , &   ! in:  2-d dew-point temperature @ 2m
 &      pu_star    , &   ! in:  2-d wind stress, u
 &      pv_star    , &   ! in:  2-d wind stress, v                             
 &      pu_10m_fg  , &   ! in:  2-d wind speed, u @ 10m
 &      pv_10m_fg  , &   ! in:  2-d wind speed, v @ 10m
 &      psh_sfc    , &   ! in:  2-d sensible heat flux @ sfc
 &      plh_sfc    , &   ! in:  2-d latent heat flux @ sfc
 &      psea_ice   , &   ! in:  2-d sea-ice matrix
 &      pland_sea  , &   ! in:  2-d land-sea matrix
 &      p_sfc      , &   ! in:  2-d pressure @ sfc
 &      pt_sfc     , &   ! in:  2-d skin temperature @ sfc   
 &      ptb_obs    , &   ! in:  3-d radiance   
 &      pslat_obs  , &   ! in:  2-d sin (latitude)  
 &      p_fg       , &   
 &      zph_fg     , &   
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
 &      ichan_act  , &
 &      inprof_act , &
 &      iprof_act  , &
 &      kid_dv)

ichannels = inchan_act * inprof_act

i_work = i1d_x * 64
j_work = i1d_x * 10

!* active profiles
if (ichannels > 0) then

!* Allocate 1D-Var OBS arrays
   allocate (zwork      (i_work))
   
   allocate (z1d_x_fg   (i1d_x))
   allocate (z1d_x_sigb (i1d_x))
   allocate (zz1d_x_fg  (i1d_x))
   allocate (z1d_x_an   (i1d_x))
   allocate (z1d_x_xt   (i1d_z))
   
   allocate (z1d_b        (i1d_x,i1d_x)) 
   allocate (z1d_b_packed (i1d_x*(i1d_x+1)/2))
   allocate (z1d_b_eval   (i1d_x))
   allocate (z1d_b_evec   (i1d_x,i1d_x))
   allocate (zz1d_b_eval  (i1d_x))
   allocate (zz1d_b_evec  (i1d_x,i1d_x))
    
   allocate (z1d_y      (i1d_y))
   allocate (z1d_y_fg   (i1d_y))
   allocate (z1d_y_an   (i1d_y))
   allocate (z1d_y_lin  (i1d_y))
   allocate (z1d_r      (i1d_y,i1d_y))
   allocate (z1d_r_inv  (i1d_y,i1d_y))

   allocate (zxn (i1d_x))
   allocate (zdj (i1d_x))
   allocate (zrz (j_work))
   allocate (iz (5))
  
   allocate (zz1d_x    (inumb,i1d_x))
   allocate (zz1d_y    (inumb,i1d_y))
   allocate (zz1d_x_xt (inumb,i1d_z)) 
   
   allocate (z1d_x_xt_an (i1d_z))
   allocate (zz1d_b      (i1d_x,i1d_x))
   allocate (z1d_a       (i1d_x,i1d_x))
   allocate (z1d_a_b     (i1d_x,i1d_x))
   allocate (z1d_a_o     (i1d_x,i1d_x))
   allocate (z1d_ht      (i1d_x,i1d_y))   
   allocate (z1d_hbht    (i1d_y,i1d_y))   
   allocate (z1d_dj_o    (inumb,i1d_y))
   allocate (z1d_dj_ox   (inumb,i1d_x))

   do j_prof = 1, inprof_act

      ifail = 0

      i_prof = iprof_act (j_prof)
      istglo = iprof_act (j_prof)
      
!* set control variables + extra fields
      z1d_x_fg (         1:  nflevg) = zt        (i_prof,1:nflevg)
      z1d_x_fg (  nflevg+1:2*nflevg) = zq        (i_prof,1:nflevg)
      z1d_x_fg (2*nflevg+1         ) = pu_10m_fg (i_prof)
      z1d_x_fg (2*nflevg+2         ) = pv_10m_fg (i_prof)
        
      z1d_x_xt (         1:  nflevg) = pten_t    (i_prof,1:nflevg)
      z1d_x_xt (  nflevg+1:2*nflevg) = pten_q    (i_prof,1:nflevg)
      z1d_x_xt (7*nflevg+1         ) = pt_2m     (i_prof)
      z1d_x_xt (7*nflevg+2         ) = pq_2m     (i_prof)
      z1d_x_xt (7*nflevg+3         ) = ptd_2m    (i_prof)
      z1d_x_xt (7*nflevg+4         ) = pu_star   (i_prof)
      z1d_x_xt (7*nflevg+5         ) = pv_star   (i_prof)
      z1d_x_xt (7*nflevg+6         ) = psh_sfc   (i_prof)
      z1d_x_xt (7*nflevg+7         ) = plh_sfc   (i_prof)
      z1d_x_xt (7*nflevg+8         ) = pland_sea (i_prof)
      z1d_x_xt (7*nflevg+9         ) = p_sfc     (i_prof)
      z1d_x_xt (7*nflevg+10        ) = pt_sfc    (i_prof)
             
!* set observations, inverse of observation error covariance matrix (diagonal)
      z1d_r     (:,:) = 0.0_JPRB
      z1d_r_inv (:,:) = 0.0_JPRB
      
      do jy = 1, i1d_y
         iy = ichan_act (jy)
         z1d_y (jy)    = ptb_obs (i_prof,iy) - ptb_bi (i_prof,iy)
         z1d_y_fg (jy) = ptb_fg (i_prof,iy)
         z1d_r (jy,jy) = robs_err (iy) ** 2.0_JPRB
         z1d_r_inv (jy,jy) = 1.0_JPRB / z1d_r (jy,jy)
      enddo
             
!* background error covariance matrix
      zlat_obs_rad = asin (pslat_obs (i_prof))
      zlon_obs_rad = acos (pclon_obs (i_prof))
      if (pslon_obs (i_prof) <= 0.0_JPRB) zlon_obs_rad = -1.0_JPRB * zlon_obs_rad 

      call onedvar_get_bgsig (p_sfc (i_prof), zlat_obs_rad, zlon_obs_rad, zsig_t, zsig_q)

      z1d_b (:,:) = 0.0_JPRB
      
      do i_lev = 1, nflevg
         do j_lev = 1, nflevg   
            z1d_b (       i_lev,       j_lev) = rcor_t (i_lev,j_lev) * zsig_t (i_lev) * zsig_t (j_lev)
            z1d_b (nflevg+i_lev,nflevg+j_lev) = rcor_q (i_lev,j_lev) * zsig_q (i_lev) * zsig_q (j_lev)
         enddo
         z1d_x_sigb (i_lev)        = zsig_t (i_lev)
         z1d_x_sigb (i_lev+nflevg) = zsig_q (i_lev)
      enddo

      z1d_b (2*nflevg+1,2*nflevg+1) = rsig_uv10 * rsig_uv10 ! 10m wind BG errors
      z1d_b (2*nflevg+2,2*nflevg+2) = rsig_uv10 * rsig_uv10
      z1d_x_sigb (2*nflevg+1)       = rsig_uv10 
      z1d_x_sigb (2*nflevg+2)       = rsig_uv10 
      
      zz1d_b_evec (:,:) = z1d_b (:,:)
      zz1d_b      (:,:) = z1d_b (:,:)
      
      if (ll_essl) then 

         ! Convert B to lower-packed storage
         ixx = 0
         do jx = 1, i1d_x
            do ix = jx, i1d_x
               ixx=ixx+1
               z1d_b_packed(ixx)=z1d_b(ix,jx)
            enddo
         enddo

         ! ESSL library: eigenvectors of a symmetric matrix 
         iopt = 1
         call dspev (iopt, z1d_b_packed, z1d_b_eval, z1d_b_evec, i1d_x, i1d_x, zwork, i_work)

         do ix = 1, i1d_x
            z1d_b_eval (ix) = max (z1d_b_eval (ix), 1.0E-12_JPRB)
         enddo

      else      
!* Eigenvectors/-values
!$OMP CRITICAL
         call dsyev ('V', 'U', i1d_x, zz1d_b_evec, i1d_x, zz1d_b_eval, zwork, i_work, info)
!$OMP END CRITICAL
         if (info /= 0) write (nulerr,*) 'DSYEV Problem: onedvar_raintb', info

         do ix = 1, i1d_x
            z1d_b_eval (ix)   = zz1d_b_eval (i1d_x+1-ix)
            z1d_b_evec (ix,:) = zz1d_b_evec (i1d_x+1-ix,:)
            if (z1d_b_eval (ix) < 1.0E-12_JPRB) z1d_b_eval (ix) = 1.0E-12_JPRB
         enddo
      endif

!* 1D-Var
      z1d_x_an (1:i1d_x) = z1d_x_fg (1:i1d_x)
                               
!* 1st dJ at FG, ie x=x_fg       
      zxn   (:) = 0.0_JPRB
      zdj   (:) = 0.0_JPRB
      zxj_o (:) = 0.0_JPRB
      zxj_b (:) = 0.0_JPRB
      i_iter = 0
      
      call onedvar_simul (i1d_x, i1d_y, i1d_z, n_max, inumb, istglo, &
       &  zxn                 , &
       &  z1d_x_fg            , &
       &  z1d_x_xt            , &
       &  z1d_b_evec          , &
       &  z1d_b_eval          , &
       &  z1d_x_sigb          , &
       &  z1d_y               , &     
       &  z1d_r_inv           , &
       &  i_iter              , &
       &  zxj_o               , &
       &  zxj_b               , &
       &  zdj                 , &
       &  ifail)
                        
      zxj_s = zxj_b (0) + zxj_o (0)       
         
!* Minimization
      zxj_e    = 0.0_JPRB
      zdxn_min = 1.0e-20_JPRB 
      zdj_1    = 0.1_JPRB * zxj_s
      zeps_g   = 1.0e-20_JPRB
      i_iter   = n_max - 1
      i_simul  = n_max - 1

      zz1d_x_fg (:) = z1d_x_fg (:) ! changed in m1qn3_1dv
    
      call m1qn3_1dv (i1d_x, i1d_y, i1d_z, n_max, inumb, istglo, &
       &  zz1d_x_fg          , &
       &  z1d_x_xt           , &
       &  z1d_b_evec         , &
       &  z1d_b_eval         , &
       &  z1d_x_sigb          , &
       &  z1d_y              , &     
       &  z1d_r_inv          , &     
       &  zxj_o              , &
       &  zxj_b              , &
       &  euclid_1dv, ctonb_1dv, ctcab_1dv , &       
       &  i1d_x              , &
       &  zxn                , &
       &  zxj_s              , &
       &  zdj                , &
       &  zdxn_min           , &
       &  zdj_1              , &
       &  zeps_g             , &
       &  i_print            , &
       &  nulerr             , &
       &  n_mode             , &
       &  i_iter             , &
       &  i_simul            , &
       &  iz                 , &
       &  zrz                , &
       &  j_work             , &
       &  ifail)

      if (i_iter == 0) ifail = ibset (ifail, 9)       
                        
      if (ifail == 0) then     
                                     
!* zxn -> x
          z1d_x_an (:) = 0.0_JPRB
          do ix = 1, i1d_x
             do jx = 1, i1d_x
                z1d_x_an (ix) = z1d_x_an (ix) + sqrt (z1d_b_eval (jx)) * z1d_b_evec (ix,jx) * zxn (jx)
             enddo
          enddo

          z1d_x_an (:) = z1d_x_an (:) + z1d_x_fg (:)
                       
!* observation operator: AN 
          zz1d_x    (inumb,:) = z1d_x_an (:)
          zz1d_x_xt (inumb,:) = z1d_x_xt (:)
     
          call onedvar_obsop (inumb, i1d_x, i1d_y, i1d_z, zz1d_x, zz1d_x_xt, zz1d_y)     
     
          z1d_x_xt_an (:) = zz1d_x_xt (inumb,:)
          z1d_y_an    (:) = zz1d_y    (inumb,:)

!* check that total cost-function decreased   
          if (i_iter > 0) then     
             zxj_s = zxj_b (         0) + zxj_o (         0)         
             zxj_e = zxj_b (i_iter - 1) + zxj_o (i_iter - 1)         
          endif    

          if (zxj_e > zxj_s) ifail = ibset (ifail, 10)     
     
!* check convergence and departures
          zdtb_norm = 0.0
          do jy = 1, i1d_y
            if (robs_err (ichan_act (jy)) < 50.0_JPRB) &
             & zdtb_norm = zdtb_norm + abs (z1d_y_an (jy) - z1d_y (jy)) / (3.0_JPRB * sqrt( z1d_r (jy,jy)))
          enddo

          if (zdtb_norm / i1d_y > 1.0_JPRB) ifail = ibset (ifail, 11) 
          
!* Check for AN departures that are significantly larger than FG departures
          ll_depar = .false.
          do jy = 1, i1d_y
            zan_dep_growth = (abs (z1d_y_an (jy) - z1d_y (jy)) - &
            & abs (z1d_y_fg (jy) - z1d_y (jy))) / sqrt( z1d_r (jy,jy))  
            ll_depar = ll_depar .or. (zan_dep_growth > rlimit_an_dep)
          enddo

          if (ll_depar) ifail = ibset (ifail, 12)
                  
!* integrate TCWV in kg/m2, check increment
          ptcwv_fg_er (i_prof) = 0.0_JPRB
          do j_lev = 1, nflevg
            zdp (j_lev) = (zph_fg (i_prof,j_lev+1) - zph_fg (i_prof,j_lev)) / rg
            
            ptcwv_an (i_prof) = ptcwv_an (i_prof) + z1d_x_an (j_lev+nflevg) * zdp (j_lev)
          enddo
          
          if (abs (ptcwv_an (i_prof) - ptcwv_fg (i_prof)) / ptcwv_fg (i_prof) > rlimit_inc) &
          &  ifail = ibset (ifail, 13)
                                              
      else   
 
!* minimisation failed          
        zz1d_x(:,:) = 0.0_JPRB
        zz1d_x_xt(:,:) = 0.0_JPRB
        z1d_y_an(:) = 0.0_JPRB
        zxj_s = 0.0_JPRB       
        zxj_e = 0.0_JPRB 
                
      endif
     
!* output
      pt_an  (i_prof,1:nflevg) = zz1d_x    (inumb,         1:  nflevg)
      pq_an  (i_prof,1:nflevg) = zz1d_x    (inumb,  nflevg+1:2*nflevg)      
      pu_10m_an (i_prof)       = zz1d_x (inumb, 2*nflevg+1) ! u10 Analysis
      pv_10m_an (i_prof)       = zz1d_x (inumb, 2*nflevg+2) ! v10 Analysis
          
      prr_an (i_prof,1:nflevg) = zz1d_x_xt (inumb,2*nflevg+1:3*nflevg)
      prs_an (i_prof,1:nflevg) = zz1d_x_xt (inumb,3*nflevg+1:4*nflevg) 
      prl_an (i_prof,1:nflevg) = zz1d_x_xt (inumb,4*nflevg+1:5*nflevg)
      pri_an (i_prof,1:nflevg) = zz1d_x_xt (inumb,5*nflevg+1:6*nflevg)
      prc_an (i_prof,1:nflevg) = zz1d_x_xt (inumb,6*nflevg+1:7*nflevg)
   
      prst_an (i_prof) = zz1d_x_xt (inumb,7*nflevg+11)  
      prco_an (i_prof) = zz1d_x_xt (inumb,7*nflevg+12) 

      kit_dv (i_prof) = i_iter       
      kid_dv (i_prof) = ifail       
                      
      do jy = 1, i1d_y
         iy = ichan_act (jy)
      
         ptb_an (i_prof,iy) = z1d_y_an (jy)
         ptb_er (i_prof,iy) = robs_err (iy)
      enddo

      if (abs (zxj_e) > 1.0E-20_JPRB)  then
          ptb_co (i_prof,:) = zxj_s / zxj_e
      else
          ptb_co (i_prof,:) = 1.0E-20_JPRB
      endif
      
!* 1D-Var H-linearity test and linear 1D-Var Analysis Error calculation
      if (ifail == 0 .and. lerain_anerr) then
!* Linearity test
          if (lerain_lintest) then      
              call onedvar_lintest (i1d_x, i1d_y, i1d_z, inumb , &      
                             &      pt        (i_prof,1:nflevg), &   ! in:  3-d temperature
                             &      pq        (i_prof,1:nflevg), &   ! in:  3-d spec. humidity
                             &      pten_t    (i_prof,1:nflevg), &   ! in:  3-d temperature tendency 
                             &      pten_q    (i_prof,1:nflevg), &   ! in:  3-d spec. humidity tendency         
                             &      pt_2m     (i_prof)         , &   ! in:  2-d temperature @ 2m
                             &      pq_2m     (i_prof)         , &   ! in:  2-d spec. humidity @ 2m
                             &      ptd_2m    (i_prof)         , &   ! in:  2-d dew-point temperature @ 2m
                             &      pu_star   (i_prof)         , &   ! in:  2-d wind stress, u
                             &      pv_star   (i_prof)         , &   ! in:  2-d wind stress, v                             
                             &      pu_10m_fg (i_prof)         , &   ! in:  2-d wind speed, u @ 10m
                             &      pv_10m_fg (i_prof)         , &   ! in:  2-d wind speed, v @ 10m
                             &      psh_sfc   (i_prof)         , &   ! in:  2-d sensible heat flux @ sfc
                             &      plh_sfc   (i_prof)         , &   ! in:  2-d latent heat flux @ sfc
                             &      psea_ice  (i_prof)         , &   ! in:  2-d sea-ice matrix
                             &      pland_sea (i_prof)         , &   ! in:  2-d land-sea matrix
                             &      p_sfc     (i_prof)         , &   ! in:  2-d pressure @ sfc
                             &      pt_sfc    (i_prof)         , &   ! in:  2-d skin temperature @ sfc   
                             &      pt_an     (i_prof,1:nflevg), &   ! in:  3-d analysis temperature
                             &      pq_an     (i_prof,1:nflevg), &   ! in:  3-d analysis spec. humidity
                             &      prr_an    (i_prof,1:nflevg), &   ! in:  3-d analysis rain flux
                             &      prs_an    (i_prof,1:nflevg), &   ! in:  3-d analysis snow flux
                             &      prl_an    (i_prof,1:nflevg), &   ! in:  3-d analysis cloud water mix. ratio
                             &      pri_an    (i_prof,1:nflevg), &   ! in:  3-d analysis cloud ice mix. ratio
                             &      prc_an    (i_prof,1:nflevg), &   ! in:  3-d analysis cloud cover  
                             &      z1d_y_lin (1:i1d_y))             ! out: 1-d linearity test

!* Overwrite cost function ration with linearity test
              ptb_co (i_prof,1:i1d_y) = z1d_y_lin (1:i1d_y)   
          endif      
      
!* Error calculation      
          z1d_ht   (:,:) = 0.0_JPRB
          z1d_hbht (:,:) = 0.0_JPRB
      
!* H^T
          do jy = 1, i1d_y
             zz1d_x    (inumb,:) = z1d_x_an    (:)
             zz1d_x_xt (inumb,:) = z1d_x_xt_an (:)
             zz1d_y    (inumb,:) = z1d_y_an    (:) 
 
             z1d_dj_o (inumb,:)  = 0.0_JPRB
             z1d_dj_o (inumb,jy) = 1.0_JPRB

             call onedvar_obsop_grad (inumb, i1d_x, i1d_y, i1d_z, &
                                   &  zz1d_x, zz1d_x_xt, zz1d_y, z1d_dj_o, z1d_dj_ox)
    
             z1d_ht (1:i1d_x,jy) = z1d_dj_ox (inumb,1:i1d_x) 
          enddo 
 
!* B, H^T R^-1 H
          z1d_a_b (:,:) = zz1d_b (:,:)
          z1d_a_o (:,:) = matmul (z1d_ht (:,:), matmul (z1d_r_inv (:,:), transpose (z1d_ht (:,:))))
  
!* H B H^T  
          z1d_hbht (:,:) = matmul (transpose (z1d_ht (:,:)), matmul (z1d_a_b (:,:), z1d_ht (:,:)))

!* Overwrite TB-observation error with H B H^T for ODB output (since R-entries are constant)
          do jy = 1, i1d_y
             iy = ichan_act (jy)
             ptb_er (i_prof,iy) = z1d_hbht (jy,jy)
          enddo     
 
          zeps = 100.0_JPRB * tiny (1.0_JPRB)
!* B^-1
          call matrixin ("CHOLESKI", .false., z1d_a_b (:,:), i1d_x, i1d_x, zeps)
  
!* A^-1 = B^-1 + H^T R^-1 H
          z1d_a (:,:) = z1d_a_b (:,:) + z1d_a_o (:,:)
  
          call matrixin ("CHOLESKI", .false., z1d_a (:,:) , i1d_x, i1d_x, zeps)
 
!* TCWV-FG/AN error, (dp^T A dp)^1/2
          z1d_tcwv_b = dot_product (zdp (1:nflevg), matmul (zz1d_b (nflevg+1:2*nflevg,nflevg+1:2*nflevg), zdp (1:nflevg)))
          z1d_tcwv_a = dot_product (zdp (1:nflevg), matmul (z1d_a  (nflevg+1:2*nflevg,nflevg+1:2*nflevg), zdp (1:nflevg)))

          ptcwv_fg_er (i_prof) = sqrt (max (0.0_JPRB, z1d_tcwv_b)) 
          ptcwv_an_er (i_prof) = sqrt (max (0.0_JPRB, z1d_tcwv_a)) 
      else
          z1d_tcwv_b = dot_product (zdp (1:nflevg), matmul (zz1d_b (nflevg+1:2*nflevg,nflevg+1:2*nflevg), zdp (1:nflevg)))
          z1d_tcwv_a = ran_err * z1d_tcwv_b

          ptcwv_fg_er (i_prof) = sqrt (max (0.0_JPRB, z1d_tcwv_b))   
          ptcwv_an_er (i_prof) = sqrt (max (0.0_JPRB, z1d_tcwv_a)) 
      endif    
  enddo

  deallocate (zxn, zdj, zrz, iz)
  deallocate (z1d_y, z1d_y_an, z1d_y_fg, z1d_y_lin, z1d_r, z1d_r_inv, zwork)       
  deallocate (zz1d_x_fg, z1d_x_fg, z1d_x_sigb, z1d_x_an, z1d_x_xt)
  deallocate (zz1d_x, zz1d_y, zz1d_x_xt)
  deallocate (z1d_dj_o, z1d_dj_ox, z1d_ht, z1d_hbht, z1d_a_b, z1d_a_o, z1d_a, zz1d_b, z1d_x_xt_an)
  deallocate (z1d_b, z1d_b_packed, z1d_b_eval, z1d_b_evec, zz1d_b_eval, zz1d_b_evec)
endif

if (lhook) call dr_hook('ONEDVAR_RAINTB',1,zhook_handle)
end subroutine onedvar_raintb
