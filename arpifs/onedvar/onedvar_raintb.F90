subroutine onedvar_raintb (      &   
! Model physics:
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
 &      pclon_obs  , &   ! in:  2-d cos longitude
 &      pslon_obs  , &   ! in:  2-d sin longitude
 &      psat_obs   , &   ! in:  2-d satellite ID !! not used,wrong type/MH
 &      pifov_obs  , &   ! in:  2-d IFOV number  !! not used,wrong type/MH
 &      pzen_obs   , &   ! in:  2-d zenith angle
! Retrievals:
 &      kid_dv     , &   ! out: q/c indicator                         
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
 &      ptb_co )         ! out: 3-d radiance, Jo_1/Jo_n 
 
 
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

!     Modifications:
!

!**** MODULES
use yomlun       , only: nulout, nulerr

!* KIND     
use parkind1     , only: jpim, jprb
use yomhook      , only: lhook,   dr_hook

!* IFS
use yomdim       , only: nflevg, nproma  
use yomgem       , only: vah, vbh
use yomcst       , only: rg
use yom_ygfl     , only: ygfl, yq  

!* 1D-VAR
use paronedvar, only: n_max, nchan_obs, &
                    & rr_limit, dtb_limit, rls_limit, &
                    & nch_obs, std_obs, n_mode
              
use yomonedvar, only: rcor_t, rcor_q, rcor_r   

implicit none                         

!**** VARIABLES
!* IN/OUTPUT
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
                                                                 & pu_10m   , &
                                                                 & pv_10m   , &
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
                                                                 & psat_obs  , & 
                                                                 & pifov_obs , & 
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

real (kind=jprb), intent (out), dimension (nproma)           ::    ptcwv_fg   , &    ! out: 2-d TCWV, FG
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

integer (kind=jpim), intent (inout), dimension (nproma)      :: kid_dv
integer (kind=jpim), intent (  out), dimension (nproma)      :: kit_dv
                   
!* OTHER
real (kind=jprb), dimension (1,nflevg)      :: zsig_t, zsig_q
real (kind=jprb), dimension (nflevg+1)      :: zph 
real (kind=jprb), dimension (nchan_obs)     :: ztb_bias
real (kind=jprb), dimension (1) :: zlat_obs_rad, zlon_obs_rad
real (kind=jprb) :: zxj_s, zxj_e, zdxn_min, zeps_g, zdj_1, zdtb_norm
real (kind=jprb), dimension (0:n_max) :: zxj_o, zxj_b

real    (kind=jprb), allocatable :: zrz (:), zxn (:), zdj (:)
integer (kind=jpim), allocatable :: iz (:), ipiv (:)

integer (kind=jpim) :: i_work, j_work, ilwork, i_iter, i_simul, i1d_x, i1d_y, i1d_z, iprofiles, i_print
integer (kind=jpim) :: i_prof, j_prof, j_chan, j_lev, i_lev, itp_lev, iy, jy, ix, jx
integer (kind=jpim) :: ichannels, inchan_act, inprof_act, ifail, jfail, inumb, istglo
integer (kind=jpim) :: ichan_act (nchan_obs), iprof_act (nproma)
logical             :: llprof1, llprof2, llprof3, llprof4
 
!* JGNR(I)
real    (kind=jprb), dimension (nproma,nflevg)            :: zut0, zvt0, zvort0, zdivt0, ztt0 
real    (kind=jprb), dimension (nproma,nflevg)            :: zut5, zvt5, zvort5, zdivt5, ztt5
real    (kind=jprb), dimension (nproma,nflevg)            :: zvort1, zdivt1, ztt1

real    (kind=jprb), dimension (nproma,nflevg,ygfl%ndim)  :: zgfl
real    (kind=jprb), dimension (nproma,nflevg,ygfl%ndim5) :: zgfl5
real    (kind=jprb), dimension (nproma,nflevg,ygfl%ndim1) :: zgflt1
real    (kind=jprb), dimension (nproma)                   :: zspt0, zspt5, zspt1

!* 1D-VAR   
real (kind=jprb), allocatable, dimension (:)   :: zwork1,  zwork2                ! for nag subroutines
real (kind=jprb), allocatable, dimension (:)   :: z1d_x_fg, z1d_x_an, zz1d_x_fg  ! control variables
real (kind=jprb), allocatable, dimension (:)   :: z1d_x_xt                       ! extra fields
real (kind=jprb), allocatable, dimension (:)   :: z1d_b_eval                     ! eigenvalues B
real (kind=jprb), allocatable, dimension (:,:) :: z1d_b, z1d_b_evec              ! background covariance matrices (B) and (B^-1)

real (kind=jprb), allocatable, dimension (:,:) :: z1d_r, z1d_r_inv               ! observation covariance matrices (R) and (R^-1)                                                    
real (kind=jprb), allocatable, dimension (:)   :: z1d_y, z1d_y_fg, z1d_y_an      ! observed radiances [K]

real (kind=jprb) :: zhook_handle

!* Externals
external euclid_1dv, ctonb_1dv, ctcab_1dv

!* INTERFACES
#include "onedvar_obsop.intfb.h"
#include "onedvar_simul.intfb.h"
#include "onedvar_get_bgsig.intfb.h"
#include "jgnri.intfb.h"
#include "abor1.intfb.h"

if (lhook) call dr_hook('ONEDVAR_RAINTB',0,zhook_handle)

!* START 
kit_dv (:) = 0 
i_print    = 0
   
!* Set dimensions for x-arrays
i1d_x  = 2 * nflevg
i1d_z  = 7 * nflevg + 14
i_work = i1d_x
j_work = i1d_x * 10
    
!* Set active profiles
inprof_act     = 0
iprof_act  (:) = 0

ptcwv_fg (:) = 0.0_JPRB
ptcwv_an (:) = 0.0_JPRB

do j_prof = 1, nproma
   llprof1 = .false.
   llprof2 = .false.
   llprof3 = .false.
   llprof4 = .false.
   
   do j_chan = 1, nchan_obs
      if (nch_obs (j_chan) /= 0 .and. ptb_obs (j_prof,j_chan) > 50.0 &
                             &  .and. ptb_obs (j_prof,j_chan) < 350.0) llprof1 = .true.
   enddo
   if (pland_sea (j_prof) < rls_limit .and. psea_ice (j_prof) < rls_limit) llprof2 = .true.
   
   do j_lev = 1, nflevg
      if (prain (j_prof,j_lev) > rr_limit .or. psnow (j_prof,j_lev) > rr_limit) llprof3 = .true.
   enddo
   if (ptb_obs (j_prof,nchan_obs-3) - ptb_obs (j_prof,nchan_obs-2) < dtb_limit) llprof4 = .true.

   if (llprof1 .and. llprof2 .and. (llprof3 .or. llprof4)) then
       inprof_act = inprof_act + 1
       iprof_act (inprof_act) = j_prof                    
   endif
enddo
    
!* Set active channels
inchan_act    = 0
ichan_act (:) = 0

do j_chan = 1, nchan_obs
   if (nch_obs (j_chan) /= 0) then
      inchan_act = inchan_act + 1
      ichan_act (inchan_act) = j_chan
   endif
enddo
ichannels = inchan_act * inprof_act
iprofiles = inprof_act
i1d_y     = inchan_act
ilwork    = i1d_y

!* active profiles
if (ichannels > 0) then
!* Allocate 1D-Var OBS arrays
   allocate (zwork1     (i_work))
   allocate (zwork2     (ilwork))
   allocate (ipiv       (ilwork))
   
   allocate (z1d_x_fg   (i1d_x))
   allocate (zz1d_x_fg  (i1d_x))
   allocate (z1d_x_an   (i1d_x))
   allocate (z1d_x_xt   (i1d_z))
   allocate (z1d_b      (i1d_x,i1d_x))
   allocate (z1d_b_eval (i1d_x))
   allocate (z1d_b_evec (i1d_x,i1d_x))
    
   allocate (z1d_y      (i1d_y))
   allocate (z1d_y_fg   (i1d_y))
   allocate (z1d_y_an   (i1d_y))
   allocate (z1d_r      (i1d_y,i1d_y))
   allocate (z1d_r_inv  (i1d_y,i1d_y))

   allocate (zxn (i1d_x))
   allocate (zdj (i1d_x))
   allocate (zrz (j_work))
   allocate (iz (5))
  
   do j_prof = 1, iprofiles
      i_prof = iprof_act (j_prof)
      
      inumb  = 1
      istglo = iprof_act (j_prof)  
  
!* set control variables + extra fields
      z1d_x_fg (         1:  nflevg) = pt        (i_prof,1:nflevg)
      z1d_x_fg (  nflevg+1:2*nflevg) = pq        (i_prof,1:nflevg)
  
      z1d_x_xt (         1:  nflevg) = pten_t    (i_prof,1:nflevg)
      z1d_x_xt (  nflevg+1:2*nflevg) = pten_q    (i_prof,1:nflevg)
      z1d_x_xt (7*nflevg+1         ) = pt_2m     (i_prof)
      z1d_x_xt (7*nflevg+2         ) = pq_2m     (i_prof)
      z1d_x_xt (7*nflevg+3         ) = ptd_2m    (i_prof)
      z1d_x_xt (7*nflevg+4         ) = pu_10m    (i_prof)
      z1d_x_xt (7*nflevg+5         ) = pv_10m    (i_prof)
      z1d_x_xt (7*nflevg+6         ) = pu_star   (i_prof)
      z1d_x_xt (7*nflevg+7         ) = pv_star   (i_prof)
      z1d_x_xt (7*nflevg+8         ) = psh_sfc   (i_prof)
      z1d_x_xt (7*nflevg+9         ) = plh_sfc   (i_prof)
      z1d_x_xt (7*nflevg+10        ) = pland_sea (i_prof)
      z1d_x_xt (7*nflevg+11        ) = p_sfc     (i_prof)
      z1d_x_xt (7*nflevg+12        ) = pt_sfc    (i_prof)
       
!* FG-predictors for bias-correction  
      itp_lev = nflevg / 3
      zph (1:nflevg+1) = vbh (0:nflevg) * p_sfc (i_prof) + vah (0:nflevg)
      
      do j_lev = 1, nflevg
         p_fg (i_prof,j_lev) = 0.5 * (zph (j_lev+1) + zph (j_lev))
         ptcwv_fg (i_prof) = ptcwv_fg (i_prof) + &
            & z1d_x_fg (j_lev+nflevg)* (zph (j_lev+1) - zph (j_lev)) / rg
         
         if (j_lev > 1 .and. j_lev < nflevg             .and. &
          &  pt   (i_prof,j_lev) < 235.0_JPRB           .and. &     
          &  p_fg (i_prof,j_lev) < 50000.0_JPRB         .and. &
          &  pt   (i_prof,j_lev-1) >= pt (i_prof,j_lev) .and. &         
          &  pt   (i_prof,j_lev+1) >  pt (i_prof,j_lev)) itp_lev = j_lev         
      enddo

      call onedvar_bias (ptcwv_fg (i_prof), ztb_bias)    
      
!* set observations 
      z1d_y (:)   = 0.0_JPRB
      z1d_r (:,:) = 0.0_JPRB
      do jy = 1, i1d_y
         iy = ichan_act (jy)
         z1d_y (jy)    = ptb_obs (i_prof,iy) - ztb_bias (iy)
         z1d_r (jy,jy) = std_obs (iy) ** 2.0_JPRB
      enddo
       
!*  inverse of observation error covariance matrix      
      z1d_r_inv (:,:) = z1d_r (:,:) 
      
      ifail = 0
      jfail = 0
      call f07adf (i1d_y, i1d_y, z1d_r_inv, i1d_y, ipiv, ifail)
      call f07ajf (i1d_y, z1d_r_inv, i1d_y, ipiv, zwork2, i1d_y, jfail)      
      if (ifail /= 0 .or. jfail /= 0) &
        & call abor1 ('ONEDVAR_RAINTB: F07ADF/F07AJF failed')
       
!* observation operator: FG 
      call onedvar_obsop (i1d_x, i1d_y, i1d_z, itp_lev, &
       &  z1d_x_fg           , &
       &  z1d_x_xt           , &
       &  z1d_y_fg)

!* background precip fluxes / cloud water/ice/coverage
      prr_fg (i_prof,1:nflevg) = z1d_x_xt (2*nflevg+1:3*nflevg)
      prs_fg (i_prof,1:nflevg) = z1d_x_xt (3*nflevg+1:4*nflevg) 
      prl_fg (i_prof,1:nflevg) = z1d_x_xt (4*nflevg+1:5*nflevg)
      pri_fg (i_prof,1:nflevg) = z1d_x_xt (5*nflevg+1:6*nflevg)
      prc_fg (i_prof,1:nflevg) = z1d_x_xt (6*nflevg+1:7*nflevg)
    
      prst_fg (i_prof) = z1d_x_xt (7*nflevg+13)
      prco_fg (i_prof) = z1d_x_xt (7*nflevg+14)
       
!* background error covariance matrix
      zlat_obs_rad (1) = asin (pslat_obs (i_prof))
      zlon_obs_rad (1) = acos (pclon_obs (i_prof))
      if (pslon_obs (i_prof) <= 0.0_JPRB) zlon_obs_rad (1) = -1.0_JPRB * zlon_obs_rad (1)

      call onedvar_get_bgsig (zlat_obs_rad, zlon_obs_rad, zsig_t, zsig_q)

      z1d_b (:,:) = 0.0_JPRB
       
      do i_lev = 1, nflevg
         do j_lev = 1, nflevg   
            z1d_b (       i_lev,       j_lev) = rcor_t (i_lev,j_lev) * zsig_t (1,i_lev) * zsig_t (1,j_lev)
!           z1d_b (nflevg+i_lev,nflevg+j_lev) = rcor_q (i_lev,j_lev) * zsig_q (1,i_lev) * zsig_q (1,j_lev)
            z1d_b (nflevg+i_lev,nflevg+j_lev) = rcor_r (i_lev,j_lev) 
         enddo
      enddo
       
      z1d_b_evec (:,:) = z1d_b (:,:)

      ifail = 0
      call F02ABF (z1d_b, i1d_x, i1d_x, z1d_b_eval, z1d_b_evec, i1d_x, zwork1, ifail)  
      if (ifail /= 0) call abor1 ('ONEDVAR_RAINTB: F02ABF failed ')
      
!* ensure lower limit for eigenvalues
      z1d_b_eval (:) = max (1.0E-12_JPRB, z1d_b_eval(:))

!* 1D-Var
      z1d_x_an (1:i1d_x) = z1d_x_fg (1:i1d_x)
              
!* 1st dJ at FG, ie x=x_fg       
      zxn   (:) = 0.0_JPRB
      zdj   (:) = 0.0_JPRB
      zxj_o (:) = 0.0_JPRB
      zxj_b (:) = 0.0_JPRB
      i_iter  = 0
       
      call onedvar_simul (i1d_x, i1d_y, i1d_z, n_max, inumb, istglo, itp_lev, &
       &  zxn                 , &
       &  z1d_x_fg            , &
       &  z1d_x_xt            , &
       &  z1d_b_evec          , &
       &  z1d_b_eval          , &
       &  z1d_y               , &     
       &  z1d_r_inv           , &
       &  i_iter              , &
       &  zxj_o               , &
       &  zxj_b               , &
       &  zdj                 )
                        
      zxj_s = zxj_b (0) + zxj_o (0)       
         
!* Minimization
      zdxn_min = 1.0e-20_JPRB 
      zdj_1    = 0.1_JPRB * zxj_s
      zeps_g   = 1.0e-20_JPRB
      i_iter   = n_max - 1
      i_simul  = n_max - 1

      zz1d_x_fg (:) = z1d_x_fg (:) ! changed in m1qn3_1dv
    
      call m1qn3_1dv (i1d_x, i1d_y, i1d_z, n_max, inumb, istglo, itp_lev, &
       &  zz1d_x_fg          , &
       &  z1d_x_xt           , &
       &  z1d_b_evec         , &
       &  z1d_b_eval         , &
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
       &  j_work)
                        
!* total cost-function   
      if (i_iter > 0) then     
         zxj_s = zxj_b (         0) + zxj_o (         0)         
         zxj_e = zxj_b (i_iter - 1) + zxj_o (i_iter - 1)         
      endif    
                   
!* zxn -> x
      z1d_x_an (:) = 0._JPRB
      do ix = 1, i1d_x
         do jx = 1, i1d_x
            z1d_x_an (ix) = z1d_x_an (ix) + sqrt (z1d_b_eval (jx)) * z1d_b_evec (ix,jx) * zxn (jx)
         enddo
      enddo

!* rh' -> q
      zspt0  (1)                  = z1d_x_xt (7*i1d_x/2+11)
      ztt0   (1,1:i1d_x/2)        = z1d_x_an (1:i1d_x/2)
      zgflt1 (1,1:i1d_x/2,yq%mp1) = z1d_x_an (i1d_x/2+1:i1d_x)
      call jgnri (inumb, istglo                           ,&
 &                zut0, zvt0, zvort0, zdivt0, ztt0, zgfl  ,&
 &                zspt0                                   ,&
 &                zut5, zvt5, zvort5, zdivt5, ztt5, zgfl5 ,&
 &                zspt5,&
 &                zvort1, zdivt1, ztt1, zgflt1, zspt1)
      z1d_x_an (i1d_x/2+1:i1d_x) = zgflt1 (1,1:i1d_x/2,yq%mp1)
                       
!* observation operator: AN 
      call onedvar_obsop (i1d_x, i1d_y, i1d_z, itp_lev, &
     &  z1d_x_an           , &
     &  z1d_x_xt           , &
     &  z1d_y_an)
    
!* check convergence and departures
      zdtb_norm = 0.0
      do jy = 1, i1d_y
         zdtb_norm = zdtb_norm + (z1d_y_an (jy) - z1d_y (jy)) ** 2.0_JPRB / (3.0_JPRB * std_obs (jy))
      enddo
        
      ifail = 0
      if (zdtb_norm / i1d_y > 1.0_JPRB .or. zxj_e > zxj_s .or. i_iter == 0) ifail = 1
      if (ifail /= 0) write (nulout,*) 'Rain 1D-Var Convergence ', ifail       

!* integrate TCWV in kg/m2
      do j_lev = 1, nflevg 
         ptcwv_an (i_prof) = ptcwv_an (i_prof) + z1d_x_an (j_lev+nflevg)* (zph (j_lev+1) - zph (j_lev)) / rg
      enddo

!* parameterised retrieval error
      ptcwv_an_er (i_prof) = max (1.0_JPRB, -1.72_JPRB + 0.26100_JPRB * ptcwv_an (i_prof) &
                              &                        - 0.00257_JPRB * ptcwv_an (i_prof) &
                              &                                       * ptcwv_an (i_prof))       
!* output
      pt_an  (i_prof,1:nflevg) = z1d_x_an (         1:  nflevg)
      pq_an  (i_prof,1:nflevg) = z1d_x_an (  nflevg+1:2*nflevg)
    
      prr_an (i_prof,1:nflevg) = z1d_x_xt (2*nflevg+1:3*nflevg)
      prs_an (i_prof,1:nflevg) = z1d_x_xt (3*nflevg+1:4*nflevg) 
      prl_an (i_prof,1:nflevg) = z1d_x_xt (4*nflevg+1:5*nflevg)
      pri_an (i_prof,1:nflevg) = z1d_x_xt (5*nflevg+1:6*nflevg)
      prc_an (i_prof,1:nflevg) = z1d_x_xt (6*nflevg+1:7*nflevg)
    
      prst_an (i_prof) = z1d_x_xt (7*nflevg+13)
      prco_an (i_prof) = z1d_x_xt (7*nflevg+14)
    
      kit_dv (i_prof) = i_iter
      kid_dv (i_prof) = ifail
       
      do jy = 1, i1d_y
         iy = ichan_act (jy)
      
         ptb_fg (i_prof,iy) = z1d_y_fg (jy)
         ptb_an (i_prof,iy) = z1d_y_an (jy)
         ptb_er (i_prof,iy) = std_obs  (iy)
         ptb_bi (i_prof,iy) = ztb_bias (iy)
         if (zxj_e /= 0.0_JPRB) ptb_co (i_prof,iy) = zxj_s / zxj_e                
      enddo
  enddo
  deallocate (zxn, zdj, zrz, iz)
  deallocate (z1d_y, z1d_y_fg, z1d_y_an, z1d_r, z1d_r_inv)       
  deallocate (zwork1, zwork2, ipiv) 
  deallocate (zz1d_x_fg, z1d_x_fg, z1d_x_an, z1d_x_xt, z1d_b, z1d_b_eval, z1d_b_evec)
endif

if (lhook) call dr_hook('ONEDVAR_RAINTB',1,zhook_handle)
end subroutine onedvar_raintb
