module vars

!************* LICENSE START *****************
!
! Copyright 2015 Marat Khairoutdinov 
! School of Marine & Atmospheric Sciences
! Stony Brook University
! This software is distributed under the terms of
! the Apache License version 2.0.
!
!************** LICENSE END ******************

use grid
use real_size

implicit none
!--------------------------------------------------------------------
! prognostic variables:

real(RR) u   (dimx1_u:dimx2_u, dimy1_u:dimy2_u, nzm) ! x-wind
real(RR) v   (dimx1_v:dimx2_v, dimy1_v:dimy2_v, nzm) ! y-wind
real(RR) w   (dimx1_w:dimx2_w, dimy1_w:dimy2_w, nz ) ! z-wind
real(RR) t   (dimx1_s:dimx2_s, dimy1_s:dimy2_s, nzm) ! moist static energy
real(RR) tke (dimx1_s:dimx2_s, dimy1_s:dimy2_s, nzm) ! SGS TKE

!--------------------------------------------------------------------
! diagnostic variables:

real(RR) p      (0:nx, (1-YES3D):ny, nzm)     ! pressure
real(RR) tabs   (nx, ny, nzm)                 ! temperature
real(RR) qv      (nx, ny, nzm)                ! water vapor
real(RR) qcl     (nx, ny, nzm)                ! liquid water  (condensate)
real(RR) qpl     (nx, ny, nzm)                ! liquid water  (precipitation)
real(RR) qci     (nx, ny, nzm)                ! ice water  (condensate)
real(RR) qpi     (nx, ny, nzm)                ! ice water  (precipitation)
real(RR) tk     (0:nxp1, (1-YES3D):nyp1, nzm) ! SGS eddyviscosity
real(RR) tkh    (0:nxp1, (1-YES3D):nyp1, nzm) ! SGS eddy conductivity
        
!--------------------------------------------------------------------
! time-tendencies for prognostic variables

real(RR) dudt   (nxp1, ny, nzm, 3)
real(RR) dvdt   (nx, nyp1, nzm, 3)
real(RR) dwdt   (nx, ny, nz,  3)

!----------------------------------------------------------------
! Temporary storage array:

real(RR) misc(nx, ny, nz)
!------------------------------------------------------------------
! fluxes at the top and bottom of the domain:

real(RR) fluxbu (nx, ny), fluxbv (nx, ny), fluxbt (nx, ny)
real(RR) fluxbq (nx, ny), fluxtu (nx, ny), fluxtv (nx, ny)
real(RR) fluxtt (nx, ny), fluxtq (nx, ny), fzero  (nx, ny)
real(RR) precsfc(nx,ny) ! surface precip. rate
real(RR) precssfc(nx,ny) ! surface ice precip. rate
                
!-----------------------------------------------------------------
! profiles 

real(RR)   t0(nzm), q0(nzm), qv0(nzm), tabs0(nzm), tl0(nzm), &
       tv0(nzm), u0(nzm), v0(nzm), &
       tg0(nzm), qg0(nzm), ug0(nzm), vg0(nzm), p0(nzm), &
       tke0(nzm), t01(nzm), q01(nzm), qp0(nzm), qn0(nzm)
!----------------------------------------------------------------
! "observed" (read from snd file) surface characteristics 

real(RR)  sstobs, lhobs, shobs
!----------------------------------------------------------------
!  Domain top stuff:

real(RR)   gamt0    ! gradient of t() at the top,K/m
real(RR)   gamq0    ! gradient of q() at the top,g/g/m

!-----------------------------------------------------------------
! reference vertical profiles:
 
real(RR)   prespot(nzm)  ! (1000./pres)**R/cp
real(RR)   rho(nzm)  ! air density at pressure levels,kg/m3 
real(RR)   rhow(nz)   ! air density at vertical velocity levels,kg/m3
real(RR)   bet(nzm)  ! = ggr/tv0
real(RR)   gamaz(nzm) ! ggr/cp*z
real(RR)   wsub(nz)   ! Large-scale subsidence velocity,m/s
real(RR)   qtend(nzm) ! Large-scale tendency for total water
real(RR)   ttend(nzm) ! Large-scale tendency for temp.
real(RR)   utend(nzm) ! Large-scale tendency for u
real(RR)   vtend(nzm) ! Large-scale tendency for v


!---------------------------------------------------------------------
! Large-scale and surface forcing:

integer nlsf! number of large-scale forcing profiles
integer nrfc! number of radiative forcing profiles
integer nsfc! number of surface forcing profiles
integer nsnd! number of observed soundings
integer nzlsf! number of large-scale forcing profiles
integer nzrfc! number of radiative forcing profiles
integer nzsnd! number of observed soundings

real(RR), allocatable :: dqls(:,:) ! Large-scale tendency for total water
real(RR), allocatable :: dtls(:,:) ! Large-scale tendency for temp.
real(RR), allocatable :: ugls(:,:) ! Large-scale wind in X-direction
real(RR), allocatable :: vgls(:,:) ! Large-scale wind in Y-direction
real(RR), allocatable :: wgls(:,:) ! Large-scale subsidence velocity,m/s
real(RR), allocatable :: pres0ls(:)! Surface pressure, mb
real(RR), allocatable :: zls(:,:)  ! Height
real(RR), allocatable :: pls(:,:)  ! Pressure
real(RR), allocatable :: dayls(:)  ! Large-scale forcing arrays time (days) 
real(RR), allocatable :: dtrfc(:,:)! Radiative tendency for pot. temp.
real(RR), allocatable :: dayrfc(:) ! Radiative forcing arrays time (days) 
real(RR), allocatable :: prfc(:,:) ! Pressure/Height
real(RR), allocatable :: sstsfc(:) ! SSTs
real(RR), allocatable :: shsfc(:)   ! Sensible heat flux,W/m2
real(RR), allocatable :: lhsfc(:)  ! Latent heat flux,W/m2
real(RR), allocatable :: tausfc(:) ! Surface drag,m2/s2
real(RR), allocatable :: daysfc(:) ! Surface forcing arrays time (days) 
real(RR), allocatable :: usnd(:,:) ! Observed zonal wind
real(RR), allocatable :: vsnd(:,:) ! Observed meriod wind
real(RR), allocatable :: tsnd(:,:) ! Observed Abs. temperature
real(RR), allocatable :: qsnd(:,:) ! Observed Moisture
real(RR), allocatable :: zsnd(:,:) ! Height
real(RR), allocatable :: psnd(:,:) ! Pressure
real(RR), allocatable :: daysnd(:) ! number of sounding samples
 
!---------------------------------------------------------------------
!  Horizontally varying stuff (as a function of xy)
!
real(RR) sstxy(0:nx,(1-YES3D):ny)!  surface temperature xy-distribution
real(RR) fcory(ny)      !  Coriolis parameter xy-distribution
real(RR) fcorzy(ny)      !  z-Coriolis parameter xy-distribution
real(RR) latitude(nx,ny)     ! latitude (degrees)
real(RR) longitude(nx,ny)     ! longitude(degrees)
real(RR) prec_xy(nx,ny) ! mean precip. rate for outout
real(RR) shf_xy(nx,ny) ! mean precip. rate for outout
real(RR) lhf_xy(nx,ny) ! mean precip. rate for outout
real(RR) lwns_xy(nx,ny) ! mean net lw at SFC
real(RR) swns_xy(nx,ny) ! mean net sw at SFC
real(RR) lwnsc_xy(nx,ny) ! clear-sky mean net lw at SFC
real(RR) swnsc_xy(nx,ny) ! clear-sky mean net sw at SFC
real(RR) lwnt_xy(nx,ny) ! mean net lw at TOA
real(RR) swnt_xy(nx,ny) ! mean net sw at TOA
real(RR) lwntc_xy(nx,ny) ! clear-sky mean net lw at TOA
real(RR) swntc_xy(nx,ny) ! clear-sky mean net sw at TOA
real(RR) solin_xy(nx,ny) ! solar TOA insolation
real(RR) pw_xy(nx,ny)   ! precipitable water
real(RR) cw_xy(nx,ny)   ! cloud water path
real(RR) iw_xy(nx,ny)   ! ice water path
real(RR) u200_xy(nx,ny) ! u-wind at 200 mb
real(RR) usfc_xy(nx,ny) ! u-wind at at the surface
real(RR) v200_xy(nx,ny) ! v-wind at 200 mb
real(RR) vsfc_xy(nx,ny) ! v-wind at the surface
real(RR) w500_xy(nx,ny) ! w at 500 mb
real(RR) qocean_xy(nx,ny) ! ocean cooling in W/m2

!----------------------------------------------------------------------
!   Vertical profiles of quantities sampled for statitistics purposes:

real(RR) &
    twle(nz), twsb(nz), tkewle(nz), &
    tkewsb(nz), precflux(nz), &
    uwle(nz), uwsb(nz), vwle(nz), vwsb(nz), &
    tkeleadv(nz), tkelepress(nz), tkelediss(nz), tkelediff(nz), &
    tkesbbuoy(nz), tkesbshear(nz),tkesbdiss(nz), tkesbdiff(nz), &
    tkelebuoy(nz), radlwup(nz), radlwdn(nz), radswup(nz), radswdn(nz), &
    radqrlw(nz), radqrsw(nz), w_max, s_acld, s_acldcold, s_ar, s_sst, &
    s_acldl, s_acldm, s_acldh,  &
    s_acldisccp, s_acldlisccp, s_acldmisccp, s_acldhisccp, s_ptopisccp, &
    s_acldmodis, s_acldlmodis, s_acldmmodis, s_acldhmodis, s_ptopmodis, &
    s_acldmisr, s_ztopmisr, s_relmodis, s_reimodis, s_lwpmodis, s_iwpmodis, &
    s_tbisccp, s_tbclrisccp, s_acldliqmodis, s_acldicemodis, &
    s_cldtauisccp,s_cldtaumodis,s_cldtaulmodis,s_cldtauimodis,s_cldalbisccp, &
    s_flns,s_flnt,s_flnsc,s_flntc,s_flds,s_fsns, &
    s_fsnt,s_fsnsc,s_fsntc,s_fsds,s_solin, &
    t2leadv(nz),t2legrad(nz),t2lediff(nz),t2leprec(nz),t2lediss(nz), &
    q2leadv(nz),q2legrad(nz),q2lediff(nz),q2leprec(nz),q2lediss(nz), &
    s2leadv(nz),s2legrad(nz),s2lediff(nz),s2lediss(nz), &
    twleadv(nz),twlediff(nz),twlepres(nz),twlebuoy(nz),twleprec(nz), &
    qwleadv(nz),qwlediff(nz),qwlepres(nz),qwlebuoy(nz),qwleprec(nz), &
    swleadv(nz),swlediff(nz),swlepres(nz),swlebuoy(nz), &
    momleadv(nz,3),momlepress(nz,3),momlebuoy(nz,3), &
    momlediff(nz,3),tadv(nz),tdiff(nz),tlat(nz), tlatqi(nz),qifall(nz),qpfall(nz)


! register functions:


real(RR), external :: esatw_crm,esati_crm,dtesatw_crm,dtesati_crm
real(RR), external :: qsatw_crm,qsati_crm,dtqsatw_crm,dtqsati_crm
integer, external :: lenstr

! energy conservation diagnostics:
 
  real(8) total_water_before, total_water_after
  real(8) total_water_evap, total_water_prec, total_water_ls

!===========================================================================
! UW ADDITIONS

! conditional average statistics, subsumes cloud_factor, core_factor, coredn_factor
integer :: ncondavg, icondavg_cld, icondavg_cor, icondavg_cordn, &
     icondavg_satdn, icondavg_satup, icondavg_env
real(RR), allocatable :: condavg_factor(:,:) ! replaces cloud_factor, core_factor
real(RR), allocatable :: condavg_mask(:,:,:,:) ! indicator array for various conditional averages
character(LEN=8), allocatable :: condavgname(:) ! array of short names
character(LEN=25), allocatable :: condavglongname(:) ! array of long names

real(RR)   qlsvadv(nzm) ! Large-scale vertical advection tendency for total water
real(RR)   tlsvadv(nzm) ! Large-scale vertical advection tendency for temperature
real(RR)   ulsvadv(nzm) ! Large-scale vertical advection tendency for zonal velocity
real(RR)   vlsvadv(nzm) ! Large-scale vertical advection tendency for meridional velocity

real(RR)   qnudge(nzm) ! Nudging of horiz.-averaged total water profile
real(RR)   tnudge(nzm) ! Nudging of horiz.-averaged temperature profile
real(RR)   unudge(nzm) ! Nudging of horiz.-averaged zonal velocity
real(RR)   vnudge(nzm) ! Nudging of horiz.-averaged meridional velocity

real(RR)   qstor(nzm) ! Storage of horiz.-averaged total water profile
real(RR)   tstor(nzm) ! Storage of horiz.-averaged temperature profile
real(RR)   ustor(nzm) ! Storage of horiz.-averaged zonal velocity
real(RR)   vstor(nzm) ! Storage of horiz.-averaged meridional velocity

real(RR)   utendcor(nzm) ! coriolis acceleration of zonal velocity
real(RR)   vtendcor(nzm) ! coriolis acceleration of meridional velocity

! 850 mbar horizontal winds
real(RR) u850_xy(nx,ny) ! zonal velocity at 850 mb
real(RR) v850_xy(nx,ny) ! meridional velocity at 850 mb

! Surface pressure
real(RR) psfc_xy(nx,ny) ! pressure (in millibar) at lowest grid point

! Saturated water vapor path, useful for computing column relative humidity
real(RR) swvp_xy(nx,ny)  ! saturated water vapor path (wrt water)

! Cloud and echo top heights, and cloud top temperature (instantaneous)
real(RR) cloudtopheight(nx,ny), echotopheight(nx,ny), cloudtoptemp(nx,ny)

! END UW ADDITIONS
!===========================================================================
! Initial bubble parameters. Activated when perturb_type = 2
  real(RR) bubble_x0  
  real(RR) bubble_y0 
  real(RR) bubble_z0 
  real(RR) bubble_radius_hor 
  real(RR) bubble_radius_ver 
  real(RR) bubble_dtemp 
  real(RR) bubble_dq 

  common /vars1/ u,v,w,t,tke,p,tabs,qv,qcl,qpl,qci,qpi,tk,tkh
  common /vars2/ dudt,dvdt,dwdt,misc,precsfc,precssfc
  common /vars3/ fluxbu,fluxbv,fluxbt,fluxbq,fluxtu,fluxtv,fluxtt,fluxtq,fzero 
  common /vars4/ t0,q0,qv0,tabs0,tl0,tv0,u0,v0,tg0,qg0, &
           ug0,vg0,p0,tke0,t01,q01,qp0,qn0,gamt0,gamq0
  common /vars5/ sstxy,fcory, fcorzy,latitude,longitude,prec_xy,shf_xy,lhf_xy,&
          lwns_xy,swns_xy,lwnsc_xy,swnsc_xy,lwnt_xy,swnt_xy,lwntc_xy,swntc_xy,&
          solin_xy,pw_xy,cw_xy,iw_xy,u200_xy,usfc_xy,v200_xy,vsfc_xy,w500_xy,&
          qocean_xy 
  common /vars6/ total_water_before, total_water_after,&
          total_water_evap, total_water_prec, total_water_ls  
  common /vars7/  u850_xy,v850_xy,psfc_xy,swvp_xy,cloudtoptemp
  common /vars8/ prespot,rho,rhow,bet,gamaz,wsub,qtend,   &
           ttend, utend,vtend
  common /vars9/ twle,twsb,tkewle,tkewsb,precflux,uwle,uwsb,vwle,&
          vwsb,tkeleadv,tkelepress,tkelediss,tkelediff, &
          tkesbbuoy,tkesbshear,tkesbdiss,tkesbdiff, &
          tkelebuoy,radlwup,radlwdn,radswup,radswdn,&
          radqrlw,radqrsw,w_max,s_acld,s_acldcold,s_ar,s_sst, &
          s_acldl,s_acldm,s_acldh,&
          s_acldisccp, s_acldlisccp, s_acldmisccp, s_acldhisccp, s_ptopisccp, &
          s_acldmodis, s_acldlmodis, s_acldmmodis, s_acldhmodis, s_ptopmodis, &
          s_acldmisr, s_ztopmisr, s_relmodis, s_reimodis, s_lwpmodis, s_iwpmodis, &
            s_tbisccp, s_tbclrisccp, s_acldliqmodis, s_acldicemodis, &
          s_cldtauisccp,s_cldtaumodis,s_cldtaulmodis,s_cldtauimodis,s_cldalbisccp, &
          s_flns,s_flnt,s_flnsc,s_flntc,s_flds,s_fsns, &
          s_fsnt,s_fsnsc,s_fsntc,s_fsds,s_solin, &
          t2leadv,t2legrad,t2lediff,t2leprec,t2lediss, &
          q2leadv,q2legrad,q2lediff,q2leprec,q2lediss, &
          s2leadv,s2legrad,s2lediff,s2lediss, &
          twleadv,twlediff,twlepres,twlebuoy,twleprec, &
          qwleadv,qwlediff,qwlepres,qwlebuoy,qwleprec, &
            swleadv,swlediff,swlepres,swlebuoy, &
          momleadv,momlepress,momlebuoy, &
          momlediff,tadv,tdiff,tlat, tlatqi,qifall,qpfall 
! common /vars10/  esatw_crm,esati_crm,dtesatw_crm,dtesati_crm, &
!        qsatw_crm,qsati_crm,dtqsatw_crm,dtqsati_crm,lenstr 
 common /vars11/ ncondavg, icondavg_cld, icondavg_cor, icondavg_cordn, &
         icondavg_satdn, icondavg_satup, icondavg_env
!         condavg_factor,condavg_mask,condavgname,condavglongname
 common /vars12/ qlsvadv,tlsvadv,ulsvadv,vlsvadv,qnudge,&
         tnudge,unudge,vnudge,qstor,tstor,ustor,vstor,utendcor,vtendcor
 common /vars13/ bubble_x0,bubble_y0,bubble_z0,bubble_radius_hor,&
         bubble_radius_ver,bubble_dtemp,bubble_dq


!$OMP THREADPRIVATE (/vars1/,/vars2/,/vars3/,/vars4/,/vars5/)
!$OMP THREADPRIVATE (/vars6/,/vars7/, /vars8/,/vars9/)
!$OMP THREADPRIVATE (/vars11/,/vars12/,/vars13/)

end module vars
