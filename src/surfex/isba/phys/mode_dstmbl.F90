!     ######spl
MODULE MODE_DSTMBL

  !PURPOSE: 
  !Take input from ISBA land surface model and
  !calculate a dust flux which is consistent with the input.

  !THEORY:
  !Based on Marticorena/Bergametti, 1995 and Zender et al 2003 (JGR)

  !CODE HISTORY
  !Code is a modified version of dstmbl.F90 in the DEAD model
  !Original version was downloaded from the DEAD homepage
  !http://dust.ess.uci.edu/dead/ on January 10th 2005

  !AUTHOR (or rather "code modifyer")
  !Alf Grini <alf.grini@cnrm.meteo.fr>

    USE MODD_DST_SURF, ONLY :  CVERMOD, XFLX_MSS_FDG_FCT
!
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE PARKIND1  ,ONLY : JPRB
!
  implicit none
  public

contains

  subroutine dustflux_get(          &
        PUSTAR,                     &!I [m/s] Wind friction speed 
        PRHOA,                     &!I [kg/m3] air density at 2m height 
        PWG,                       &!I [m3/m3] volumetric water content 
        PZ0,                       &!I [m] roughness length of surface
        PWSAT,                     &!I [m3 m-3] saturation liquid water content
        PCLAY,                     &!I [frc] mass fraction clay
        PSAND,                     &!I [frc] mass fraction sand
        PWIND10M,                  &!I [m/s] wind at 10m altitude
        PSFDST,                    &!O [kg/m2/sec] Vertical dust flux
        KSIZE                     &!I [nbr] number of points for calculation
        ) 

    USE MODE_DSTMBLUTL                     !Dust mobilization subroutines
    USE MODD_DST_SURF, ONLY :  CVERMOD, XFLX_MSS_FDG_FCT

    implicit none
    
    !INPUT, set their dimensions to their passed lengths or to KSIZE ?
    integer, intent(in)                  :: KSIZE    ![nbr] length of passed arrays
    real, intent(in), dimension(KSIZE)   :: PUSTAR   ![m/s] wind friction speed
    real, intent(in), dimension(KSIZE)   :: PRHOA    ![kg/m3] air density
    real, intent(in), dimension(KSIZE)   :: PCLAY    ![frc] mass fraction clay
    real, intent(in), dimension(KSIZE)   :: PSAND    ![frc] mass fraction sand
    real, intent(in), dimension(KSIZE)   :: PWG      ![m3 m-3] volumetric water fraction
    real, intent(in), dimension(KSIZE)   :: PWSAT    ![m3 m-3] saturation water content
    real, intent(in), dimension(KSIZE)   :: PZ0      ![m] surface roughness length
    real, intent(in), dimension(KSIZE)   :: PWIND10M ![m/s] wind at 10m altitude

    !OUTPUT the flux of dust
    real, intent(out), dimension(KSIZE)  :: PSFDST   ! [kg m-2 s-1] Output flux of atmospheric dust

!!!!!!!&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&!!!!!!

!#ifdef AlG01
!    real,parameter::XFLX_MSS_FDG_FCT=28. ! [frc] Global mass flux tuning factor (a posteriori)
!#else
!    real,parameter::XFLX_MSS_FDG_FCT=7.0e-4 ! [frc] Global mass flux tuning factor (a posteriori)
!    real,parameter::XFLX_MSS_FDG_FCT=21.0e-4 ! [frc] Global mass flux tuning factor (a posteriori)
    !real,parameter::XFLX_MSS_FDG_FCT=12.0e-4 ! [frc] values used in Masdev47
    real,parameter::flx_mss_fdg_fctm=4.0e-4 ! [frc] Global mass flux tuning factor (a posteriori) (proposez by Pierre)

!#endif
    real,parameter::hgt_rfr=10.0 ! [m] Reference height for mobilization processes
    real,parameter::hgt_zpd_mbl=0.0 ! [m] Zero plane displacement for erodible surfaces
    real,parameter::rgh_mmn_mbl=100.0e-6 ! [m] Roughness length momentum for erodible surfaces MaB95 p. 16420, GMB98 p. 6205
    ! fxm: rgh_mmn_smt set to 33.3e-6 um, MaB95 p. 16426 recommend 10.0e-6
    real,parameter::rgh_mmn_smt=33.3e-6 ! [m] Smooth roughness length MaB95 p. 16426, MaB97 p. 4392, GMB98 p. 6207
    real,parameter::wnd_min_mbl=1.0 ! [m s-1] Minimum windspeed used for mobilization 
    real,parameter::wnd_frc_rsl=0.95d0 ! [frc] Fraction of wind PDF to resolve 

    !Define local variables:
    logical,allocatable :: flg_mbl(:)          ![frc] Mobilization candidate flag
    real, allocatable   :: frc_thr_ncr_drg(:)  ![frc] fraction by which drag partitioning increases threshold wind
    real, allocatable   :: frc_thr_ncr_wtr(:)  ![frc] Fraction by which soil wetness increases threshold wind
    real, allocatable   :: gwc_sfc(:)          ![kg/kg] Gravimetric water content
    real, allocatable   :: wnd_frc_thr_slt(:)  ![m/s] Threshold wind friction speed when all effects taken into account
    real, allocatable   :: wnd_frc_slt(:)         ![m/s] wind friction speed after modified for saltation feedbacks
    real, allocatable   :: flx_mss_hrz_slt_ttl_wbn(:) ![kg m-1 s-1] Vertically integrated horizontal saltation soil flux for a wind bin 
    real, allocatable   :: flx_mss_vrt_dst_ttl_wbn(:)     ![kg m-2 s-1]
    real, allocatable   :: wnd_rfr_thr_slt(:)             ![m s-1] Threshold wind speed at reference level
    real, allocatable   :: mbl_bsn_fct(:)                 ![frc] enhancement factor for grid cells with higher erodibility
    real, allocatable   :: dst_slt_flx_rat_ttl(:)         ![m-1] ratio of vertical to horizontal flux (alpha in several papers)
    real, allocatable   :: ZCLAY(:)                       ![frc] dummy for fraction of clay
    real, allocatable   :: wnd_rfr(:)                     ![m s-1] wind speed at reference level    
    real, allocatable   :: ZSILT(:)                       ![frc] dummy for fraction of silt 
    real, allocatable   :: ZTEXT(:)                       !soil texture
    real, allocatable   :: ZWPRM(:)                       !threshold soil wetness

    integer             :: i                   !Counter for number of points (used in loops)
    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    
    !Allocate the local variables
    IF (LHOOK) CALL DR_HOOK('MODE_DSTMBL:DUSTFLUX_GET',0,ZHOOK_HANDLE)
    allocate (flg_mbl(KSIZE))
    allocate (frc_thr_ncr_drg(KSIZE))
    allocate (frc_thr_ncr_wtr(KSIZE))
    allocate (gwc_sfc(KSIZE))
    allocate (wnd_frc_thr_slt(KSIZE))
    allocate (wnd_frc_slt(KSIZE))
    allocate (flx_mss_hrz_slt_ttl_wbn(KSIZE))
    allocate (flx_mss_vrt_dst_ttl_wbn(KSIZE))
    allocate (wnd_rfr_thr_slt(KSIZE))
    allocate (mbl_bsn_fct(KSIZE))
    allocate (dst_slt_flx_rat_ttl(KSIZE))
    allocate (ZCLAY(KSIZE))
    allocate (wnd_rfr(KSIZE))
    allocate (ZSILT(KSIZE))
    allocate (ZTEXT(KSIZE))
    allocate (ZWPRM(KSIZE))
    !Set fraction of clay to 20, this does not work anyway
    ZCLAY(:)=0.2

    !Initialize mobilization candidate flag
    flg_mbl(:)=.TRUE.
    
    !Initialize vertical dust flux
    flx_mss_vrt_dst_ttl_wbn(:)=0.d0

    !fxm: Get erodibility limitation factor, use something connected to amount of sand
    !Discuss with Valery Masson
    mbl_bsn_fct(:)=PSAND(:)
!
!!! utilis� dans le calcul de l'effet Owen 
    wnd_rfr(:) = PWIND10M(:)                    ! proposed
!
    ! Factor by which surface roughness increases threshold friction velocity 
    !++grini: fxm: USE WHOLE ARRAY OF Z0 INSTEAD OF ONLY RGH_MMN_MBL AS IN OLD CODE
    call frc_thr_ncr_drg_get( &
          frc_thr_ncr_drg,  &! O [frc] Factor by which surface roughness increases threshold friction velocity
          PZ0,             &! I [m] Roughness length momentum for this (erodible) surface
          rgh_mmn_smt,   &!I [m] Smooth roughness length
          KSIZE,          &!I [nbr] loop size
          KSIZE )         !I [nbr] dimension size 

    ! Convert volumetric water content to gravimetric water content
    call vwc2gwc( &
          flg_mbl,  &! I [flg] Mobilization candidate flag
          gwc_sfc,  &! O [kg kg-1] Gravimetric water content
          PWSAT,    &! I [m3 m-3] Saturated volumetric water content (sand-dependent)
          PWG,      &! I [m3 m-3] Volumetric water content
          KSIZE,    &! I [nbr] loop size
          KSIZE)     ! I [nbr] array dimension 
         
!
  if (CVERMOD=='CMDVER') then    
!
  do i = 1, KSIZE
    ZSILT(i) = 1.0 - PCLAY(i) - PSAND(i)    
     if (ZSILT(i)<=0.) ZSILT(i) = 0.0
!      
      if (PCLAY(i) < 7E-2) then
          if ((PSAND(i) <=1.).and.(PSAND(i)>=(0.3*PCLAY(i)+0.87))) then
!          ZTEXT(i)=1.       !Sand
          ZWPRM(i)= 2.5E-2
          elseif ((PSAND(i) <(0.3*PCLAY(i)+0.87)).and.(PSAND(i)>=(PCLAY(i)+0.7))) then
!          ZTEXT(i)=2.       !Loamy Sand
          ZWPRM(i)= 3.E-2
          elseif ((PSAND(i) <(PCLAY(i)+0.7)).and.(PSAND(i)>=(0.5 -PCLAY(i)))) then
!          ZTEXT(i)=3.       !Sandy Loam
          ZWPRM(i)= 3.5E-2
          elseif ((ZSILT(i) <0.8).and.(ZSILT(i)>=0.5)) then
!          ZTEXT(i)=4.       !Silt Loam
          ZWPRM(i)= 5.E-2
          elseif ((ZSILT(i) <1.).and.(ZSILT(i)>=0.8)) then
!          ZTEXT(i)=12.       !Silt
          ZWPRM(i)= 5.E-2
          endif       
      endif
!  
      if ((PCLAY(i) < 10E-2).and.(PCLAY(i)>=7E-2)) then
          if ((PSAND(i) <0.93).and.(PSAND(i)>=(0.3*PCLAY(i)+0.87))) then
!          ZTEXT(i)=1.       !Sand
          ZWPRM(i)= 2.5E-2
          elseif ((PSAND(i) <(0.3*PCLAY(i)+0.87)).and.(PSAND(i)>=(PCLAY(i)+0.7))) then
!          ZTEXT(i)=2.       !Loamy Sand
          ZWPRM(i)= 3.E-2
          elseif ((PSAND(i) <(PCLAY(i)+0.7)).and.(PSAND(i)>=0.52)) then
!          ZTEXT(i)=3.       !Sandy Loam
          ZWPRM(i)= 3.5E-2
          elseif ((PSAND(i) <0.52).and.(PSAND(i)>=(0.5 -PCLAY(i)))) then
!          ZTEXT(i)=5.       !Loam
          ZWPRM(i)= 4.5E-2
          elseif ((ZSILT(i) <0.8).and.(ZSILT(i)>=0.5)) then
!          ZTEXT(i)=4.       !Silt Loam
          ZWPRM(i)= 5.E-2
          elseif ((ZSILT(i) <1.).and.(ZSILT(i)>=0.8)) then
!          ZTEXT(i)=12.       !Silt
          ZWPRM(i)= 5.E-2
          endif       
      endif
!
      if ((PCLAY(i) < 12E-2).and.(PCLAY(i)>=10E-2)) then
          if ((PSAND(i) <0.9).and.(PSAND(i)>=(PCLAY(i)+0.7))) then
!          ZTEXT(i)=2.       !Loamy Sand
          ZWPRM(i)= 3.E-2
          elseif ((PSAND(i) <(PCLAY(i)+0.7)).and.(PSAND(i)>=0.52)) then
!          ZTEXT(i)=3.       !Sandy Loam
          ZWPRM(i)= 3.5E-2
          elseif ((PSAND(i) <0.52).and.(PSAND(i)>=0.5 - PCLAY(i))) then
!          ZTEXT(i)=5.       !Loam
          ZWPRM(i)= 4.5E-2
          elseif ((ZSILT(i) <0.8).and.(ZSILT(i)>=0.5)) then
!          ZTEXT(i)=4.       !Silt Loam
          ZWPRM(i)= 5.E-2
          elseif ((ZSILT(i) <1.).and.(ZSILT(i)>=0.8)) then
!          ZTEXT(i)=12.       !Silt
          ZWPRM(i)= 5.E-2
          endif       
      endif
!      
      if ((PCLAY(i) < 15E-2).and.(PCLAY(i)>=12E-2)) then
          if ((PSAND(i) <0.88).and.(PSAND(i)>=(PCLAY(i)+0.7))) then
!          ZTEXT(i)=2.       !Loamy Sand
          ZWPRM(i)= 3.E-2
          elseif ((PSAND(i) <(PCLAY(i)+0.7)).and.(PSAND(i)>=0.52)) then
!          ZTEXT(i)=3.       !Sandy Loam
          ZWPRM(i)= 3.5E-2
          elseif ((PSAND(i) <0.52).and.(PSAND(i)>=(0.5 - PCLAY(i)))) then
!          ZTEXT(i)=5.       !Loam
          ZWPRM(i)= 4.5E-2
          elseif ((ZSILT(i) <0.88).and.(ZSILT(i)>=0.5)) then
!          ZTEXT(i)=4.       !Silt Loam
          ZWPRM(i)= 5.E-2
          endif       
      endif
!
      if ((PCLAY(i) < 20E-2).and.(PCLAY(i)>=15E-2)) then
          if ((PSAND(i) <0.85).and.(PSAND(i)>=0.52)) then
!          ZTEXT(i)=3.       !Sandy Loam
          ZWPRM(i)= 3.5E-2
          elseif ((PSAND(i) <0.52).and.(PSAND(i)>=(0.5 - PCLAY(i)))) then
!          ZTEXT(i)=5.       !Loam
          ZWPRM(i)= 4.5E-2
          elseif ((ZSILT(i) <0.85).and.(ZSILT(i)>=0.5)) then
!          ZTEXT(i)=4.       !Silt Loam
          ZWPRM(i)= 5.E-2
          endif       
      endif
!
      if ((PCLAY(i) < 28E-2).and.(PCLAY(i)>=20E-2)) then
          if ((ZSILT(i) <0.28).and.(ZSILT(i)>=0.)) then
!          ZTEXT(i)=6.       !Sandy Clay Loam
          ZWPRM(i)= 6.E-2
          elseif ((ZSILT(i) <0.5).and.(ZSILT(i)>=0.28)) then
!          ZTEXT(i)=5.       !Loam
          ZWPRM(i)= 4.5E-2
          elseif ((ZSILT(i) <0.8).and.(ZSILT(i)>=0.5)) then
!          ZTEXT(i)=4.       !Silt Loam
          ZWPRM(i)= 5.E-2
          endif       
      endif
!
      if ((PCLAY(i) < 36E-2).and.(PCLAY(i)>=28E-2)) then
          if ((PSAND(i) <0.72).and.(PSAND(i)>=0.45)) then
!          ZTEXT(i)=6.       !Sandy Clay Loam
          ZWPRM(i)= 6.E-2
          elseif ((PSAND(i) <0.45).and.(PSAND(i)>=0.2)) then
!          ZTEXT(i)=8.       !Clay Loam
          ZWPRM(i)= 6.8E-2
          elseif ((PSAND(i) <0.2).and.(PSAND(i)>=0.)) then
!          ZTEXT(i)=7.       !Silty Clay Loam
          ZWPRM(i)= 6.8E-2
          endif       
      endif
!      
      if ((PCLAY(i) < 40E-2).and.(PCLAY(i)>=36E-2)) then
          if ((PSAND(i) <0.64).and.(PSAND(i)>=0.45)) then
!          ZTEXT(i)=9.       !Sandy Clay
          ZWPRM(i)= 10.E-2
          elseif ((PSAND(i) <0.45).and.(PSAND(i)>=0.2)) then
!          ZTEXT(i)=8.       !Clay Loam
          ZWPRM(i)= 6.8E-2
          elseif ((PSAND(i) <0.2).and.(PSAND(i)>=0.)) then
!          ZTEXT(i)=7.       !Silty Clay Loam
          ZWPRM(i)= 6.8E-2
          endif       
      endif
!
      if ((PCLAY(i) < 55E-2).and.(PCLAY(i)>=40E-2)) then
          if ((PSAND(i) <0.60).and.(PSAND(i)>=0.45)) then
!          ZTEXT(i)=9.       !Sandy Clay
          ZWPRM(i)= 10.E-2
          elseif ((PSAND(i) <0.45).and.(PSAND(i)>=0.05).and.(ZSILT(i) <0.40).and.(ZSILT(i)>=0.)) then
!          ZTEXT(i)=11.       !Clay
          ZWPRM(i)= 11.5E-2
          elseif ((ZSILT(i) <0.60).and.(ZSILT(i)>=0.40)) then
!          ZTEXT(i)=10.       !Silty Clay
          ZWPRM(i)= 10.5E-2
          endif       
      endif
!
      if ((PCLAY(i) < 60E-2).and.(PCLAY(i)>=55E-2)) then
          if ((ZSILT(i) <0.40).and.(ZSILT(i)>=0.)) then
!          ZTEXT(i)=11.       !Clay
          ZWPRM(i)= 11.5E-2
          elseif ((ZSILT(i) <0.45).and.(ZSILT(i)>=0.40)) then
!          ZTEXT(i)=10.       !Silty Clay
          ZWPRM(i)= 10.5E-2
          endif       
      endif
!
      if ((PCLAY(i) < 100E-2).and.(PCLAY(i)>=60E-2)) then
          if ((ZSILT(i) <0.40).and.(ZSILT(i)>=0.)) then
!          ZTEXT(i)=11.       !Clay
          ZWPRM(i)= 11.5E-2
          endif       
      endif
!
  enddo  
!  
    ! Factor by which soil moisture increases threshold friction velocity 
frc_thr_ncr_wtr(:) = 1.
    do i=1,KSIZE
       if (flg_mbl(i)) then
          ! Adjust threshold velocity for inhibition by moisture
          if (gwc_sfc(i) > ZWPRM(i)) &
                frc_thr_ncr_wtr(i)=sqrt(1.0d0+1.21d0*(100.0d0*(gwc_sfc(i)-ZWPRM(i)))**0.68d0) ! [frc] FMB99 p. 155 (15) 
       endif ! endif flg_mbl
    end do   ! end loop over lon

!
    ! fxm: Use surface density not midlayer density
    call wnd_frc_thr_slt_get(                      &!++grini: Removed variables which were not used
          PRHOA,    &! I [kg m-3] Midlayer density
          wnd_frc_thr_slt,      &! O [m s-1] Threshold friction velocity for saltation
          KSIZE,                &! I [nbr] loop dimension
          KSIZE )                ! I [nbr] Array dimension  


    do i=1,KSIZE
       wnd_frc_thr_slt(i)=          &! [m s-1] Threshold friction velocity for saltation
             wnd_frc_thr_slt(i)*     &! [m s-1] Threshold for dry, flat ground
             frc_thr_ncr_wtr(i)  *   &! [frc] Adjustment for moisture
             frc_thr_ncr_drg(i)       ! [frc] Adjustment for roughness            ! proposed 
    end do                           ! end loop over elements

!
    ! Threshold saltation wind speed
    !Needed for the saltation feedback roughening effect
    do i=1,KSIZE
       if (flg_mbl(i)) then
          wnd_rfr_thr_slt(i)=  &! [m s-1] Threshold 10 m wind speed for saltation
                wnd_rfr(i)*wnd_frc_thr_slt(i)/PUSTAR(i) !++alfgr  
       endif                  ! endif flg_mbl
    end do                    ! end loop over lon


    !CHECK IF THIS CAN BE USED EASILY
    !NEEDS 10M WIND SPEED WHICH IS MAYBE KNOWN MAYBE NOT !
    ! Saltation increases friction speed by roughening surface
    call wnd_frc_slt_get( &
         flg_mbl,           &! I [flg] Mobilization candidate flag
          PUSTAR,           &! I [m s-1] Surface friction velocity
          wnd_frc_slt,      &! O [m s-1] Saltating friction velocity
          wnd_rfr,          &! I [m s-1] Wind speed at reference height
          wnd_rfr_thr_slt,  &! I [m s-1] Threshold 10 m wind speed for saltation
          KSIZE,            &!I [nbr] loop size
          KSIZE )            !I [nbr] array dimension size 

    ! Horizontal streamwise mass flux for old "bulk" formulation
    call flx_mss_hrz_slt_ttl_Whi79_get( &
          PRHOA,  &! I [kg m-3] Midlayer density
          flg_mbl,  &! I [flg] Mobilization candidate flag
          flx_mss_hrz_slt_ttl_wbn,  &! O [kg m-1 s-1] Vertically integrated streamwise mass flux in wind bin
          wnd_frc_slt,  &! I [m s-1] Saltating friction velocity
          wnd_frc_thr_slt,  &! I [m s-1] Threshold friction speed for saltation
          KSIZE,            &! I [nbr] loop size
          KSIZE )            ! I [nbr] array dimension size 


    ! Apply land surface and vegetation limitations and global tuning factor
    do i=1,KSIZE
       ! Vertically integrated streamwise mass flux in wind bin
       flx_mss_hrz_slt_ttl_wbn(i)=flx_mss_hrz_slt_ttl_wbn(i)  &! [kg m-2 s-1]
            !*lnd_frc_mbl(i) & ! [frc] Bare ground fraction
             *mbl_bsn_fct(i)   &! [frc] Erodibility factor
             *flx_mss_fdg_fctm  ! [frc] Global mass flux tuning factor (empirical) 
    end do ! end loop over lon

    ! Vertical dust mass flux
    call flx_mss_vrt_dst_ttl_Aust_get( &
          dst_slt_flx_rat_ttl,  &! O [m-1] Ratio of vertical dust flux to streamwise mass flux
          flg_mbl,  &! I [flg] Mobilization candidate flag
          flx_mss_hrz_slt_ttl_wbn,  &! I [kg m-1 s-1] Vertically integrated streamwise mass flux
          flx_mss_vrt_dst_ttl_wbn,  &! O [kg m-2 s-1] Total vertical mass flux of dust
          PRHOA, &! I                      ! proposed
          wnd_frc_thr_slt,  &! I [m s-1] Threshold friction speed for saltation
          KSIZE,   &!I [nbr] loop size
          KSIZE )   !I [nbr] array dimension size 
  else
!

    ! Factor by which soil moisture increases threshold friction velocity 
    call frc_thr_ncr_wtr_get( &
          flg_mbl,  &! I [flg] Mobilization candidate flag
          frc_thr_ncr_wtr,  &! O [frc] Factor by which moisture increases threshold friction velocity
          PCLAY,  &! I [kg kg-1] Mass fraction of clay
          gwc_sfc, &! I [kg kg-1] Gravimetric water content
          KSIZE ,  &!I [nbr] loop size
          KSIZE )   !I [nbr] dimension size 

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! fxm: Use surface density not midlayer density
    call wnd_frc_thr_slt_get(                      &!++grini: Removed variables which were not used
          PRHOA,    &! I [kg m-3] Midlayer density
          wnd_frc_thr_slt,      &! O [m s-1] Threshold friction velocity for saltation
          KSIZE,                &! I [nbr] loop dimension
          KSIZE )                ! I [nbr] Array dimension 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    do i=1,KSIZE
       wnd_frc_thr_slt(i)=  &! [m s-1] Threshold friction velocity for saltation
             wnd_frc_thr_slt(i)*  &! [m s-1] Threshold for dry, flat ground
             frc_thr_ncr_wtr(i)  !*  ! [frc] Adjustment for moisture
       !frc_thr_ncr_drg(i) ! [frc] Adjustment for roughness
     end do                    ! end loop over elements 

    ! Threshold saltation wind speed
    !Needed for the saltation feedback roughening effect
    !do i=1,KSIZE
    !   if (flg_mbl(i)) then
    !      wnd_rfr_thr_slt(i)= & ! [m s-1] Threshold 10 m wind speed for saltation
    !           wnd_rfr(i)*wnd_frc_thr_slt(i)/PUSTAR(i) !++alfgr 
    !   endif                  ! endif flg_mbl
    !end do                    ! end loop over lon


    !CHECK IF THIS CAN BE USED EASILY
    !NEEDS 10M WIND SPEED WHICH IS MAYBE KNOWN MAYBE NOT !
    ! Saltation increases friction speed by roughening surface
    !call wnd_frc_slt_get( &
    !    flg_mbl, & ! I [flg] Mobilization candidate flag
    !     PUSTAR, & ! I [m s-1] Surface friction velocity
    !     wnd_frc_slt, & ! O [m s-1] Saltating friction velocity
    !     wnd_rfr, & ! I [m s-1] Wind speed at reference height
    !     wnd_rfr_thr_slt) ! I [m s-1] Threshold 10 m wind speed for saltation

    !Skip the roughening of surface effect for now, and 
    !just use the wind friction speed as it is modified
    !by drag partitioning
    wnd_frc_slt(:)=PUSTAR(:)/frc_thr_ncr_drg(:) 

    ! Horizontal streamwise mass flux for old "bulk" formulation
    call flx_mss_hrz_slt_ttl_Whi79_get( &
          PRHOA,  &! I [kg m-3] Midlayer density
          flg_mbl,  &! I [flg] Mobilization candidate flag
          flx_mss_hrz_slt_ttl_wbn,  &! O [kg m-1 s-1] Vertically integrated streamwise mass flux in wind bin
          wnd_frc_slt,  &! I [m s-1] Saltating friction velocity
          wnd_frc_thr_slt,  &! I [m s-1] Threshold friction speed for saltation
          KSIZE,            &! I [nbr] loop size
          KSIZE )            ! I [nbr] array dimension size 


    ! Apply land surface and vegetation limitations and global tuning factor
    do i=1,KSIZE
       ! Vertically integrated streamwise mass flux in wind bin
       flx_mss_hrz_slt_ttl_wbn(i)=flx_mss_hrz_slt_ttl_wbn(i)  &! [kg m-2 s-1]
            !*lnd_frc_mbl(i) & ! [frc] Bare ground fraction
             *mbl_bsn_fct(i)  &! [frc] Erodibility factor
             *XFLX_MSS_FDG_FCT  ! [frc] Global mass flux tuning factor (empirical) 
    end do ! end loop over lon
    
    ! Vertical dust mass flux
    call flx_mss_vrt_dst_ttl_MaB95_get( &
          dst_slt_flx_rat_ttl,  &! O [m-1] Ratio of vertical dust flux to streamwise mass flux
          flg_mbl,  &! I [flg] Mobilization candidate flag
          flx_mss_hrz_slt_ttl_wbn,  &! I [kg m-1 s-1] Vertically integrated streamwise mass flux
          flx_mss_vrt_dst_ttl_wbn,  &! O [kg m-2 s-1] Total vertical mass flux of dust
          ZCLAY, &! I [kg kg-1] Mass fraction clay
          KSIZE,   &!I [nbr] loop size
          KSIZE )   !I [nbr] array dimension size 
!
  endif

    !Assign the output vertical dust flux to the value calculated
    !PSFDST(:) = flx_mss_vrt_dst_ttl_wbn(:)

    PSFDST(:) = dst_slt_flx_rat_ttl(:)  * flx_mss_hrz_slt_ttl_wbn(:)

    !Free memory for allocated local variables
    deallocate (flg_mbl)
    deallocate (frc_thr_ncr_drg)
    deallocate (frc_thr_ncr_wtr)
    deallocate (gwc_sfc)
    deallocate (wnd_frc_thr_slt)
    deallocate (wnd_frc_slt)
    deallocate (flx_mss_hrz_slt_ttl_wbn)
    deallocate (flx_mss_vrt_dst_ttl_wbn)
    deallocate (wnd_rfr_thr_slt)
    deallocate (mbl_bsn_fct)
    deallocate (dst_slt_flx_rat_ttl)
    deallocate (ZCLAY)
    deallocate (wnd_rfr)
    deallocate (ZSILT)
    deallocate (ZWPRM)
    deallocate (ZTEXT)
    IF (LHOOK) CALL DR_HOOK('MODE_DSTMBL:DUSTFLUX_GET',1,ZHOOK_HANDLE)

  end subroutine dustflux_get

END MODULE MODE_DSTMBL
