SUBROUTINE CMEM_INIT (cmem_var, kproma)

! Purpose :
! -------
! Compute Optical depths and soil roughness 
   
! Interface :
! ---------

! Method :
! ------
! Externals :
! ---------

! Internal variables
! ------------------
! Authors :
!     Thomas Holmes and Patricia de Rosnay  August 2007
!     Modifications: 
!     Patricia de Rosnay ECMWF  v1.1 Dec  2007 (Grib and ASCII options)
!                               v1.2 February 2008 (Netcdf option added)
!                               v1.3 April 2008
!                               v1.4 November 2008
!                               v2.0 December 2008 (Grib API option added: default option instead of grib)
!   Joaquin Munoz Sabater ECMWF     Feb 2010 --> IFS interface
!   Joaquin Munoz Sabater ECMWF     Nov 2012 --> Avoid failing over sea using Wtexture for roughness
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMLUN   , ONLY : NULOUT
USE YOMCMEMTYPES
USE YOMCMEMPAR, ONLY : CIRGHR, CIATM, CIVEG, LGPRINT,nobs_atm,kcm, ip_rgh_surf, tfreeze,  fghz 
!USE YOMCMEMFIELDS, ONLY: N, JJ, fwc,fsand,fclay,frho_b,fp,falpha,fwp,fsal_wat,fwater, fh,ftau_atm, 
!USE YOMCMEMSOIL, ONLY : rho_s, sal_sea, sal_soil

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var
INTEGER(KIND=JPIM), INTENT(IN)     :: kproma

INTEGER(KIND=JPIM) :: i
REAL(KIND=JPRB) :: rvcov(0:20)
REAL(KIND=JPRB) :: rvlai(0:20)
INTEGER(KIND=JPIM) :: RVTV(0:20)
REAL(KIND=JPRB) :: b(0:7)
REAL(KIND=JPRB) :: b1(0:7)
REAL(KIND=JPRB) :: b2(0:7)
REAL(KIND=JPRB) :: b3(0:7)
REAL(KIND=JPRB) :: VWC(0:7)

REAL(KIND=JPRB) :: ZNrh(0:7)
REAL(KIND=JPRB) :: ZNrv(0:7)
REAL(KIND=JPRB) :: Ztth(0:7)
REAL(KIND=JPRB) :: Zttv(0:7)
REAL(KIND=JPRB) :: Zhr(0:7)
REAL(KIND=JPRB) :: Zw_eff(0:7,2)

REAL(KIND=JPRB) :: hr_min
REAL(KIND=JPRB) :: hr
REAL(KIND=JPRB) :: fc(kproma)
REAL(KIND=JPRB) :: wt(kproma)
REAL(KIND=JPRB) :: xlc

! Local variables (structure type) : ************************************************
! Soil
   REAL(KIND = JPRB) :: rho_s  
   REAL(KIND = JPRB) :: sal_sea
   REAL(KIND = JPRB) :: sal_soil
! General fields
  REAL(KIND = JPRB),POINTER :: ftair(:) 
  REAL(KIND = JPRB),POINTER :: ftb_au(:)  
  REAL(KIND = JPRB),POINTER :: ftb_ad(:)  
  REAL(KIND = JPRB),POINTER :: ftfrac(:,:)  
  REAL(KIND = JPRB),POINTER :: fNrh_L(:)
  REAL(KIND = JPRB),POINTER :: fNrh_H(:)
  REAL(KIND = JPRB),POINTER :: fNrv_L(:)
  REAL(KIND = JPRB),POINTER :: fNrv_H(:)
  REAL(KIND = JPRB),POINTER :: ftth(:,:)
  REAL(KIND = JPRB),POINTER :: fttv(:,:)
  REAL(KIND = JPRB),POINTER :: fw_effL(:,:)
  REAL(KIND = JPRB),POINTER :: fw_effH(:,:)
  REAL(KIND = JPRB),POINTER :: fhrmodel(:,:)
  REAL(KIND = JPRB),POINTER :: fwc_veg(:,:) 
  REAL(KIND = JPRB),POINTER :: fb(:,:) 
  REAL(KIND = JPRB),POINTER :: ftauN(:,:)
  REAL(KIND = JPRB),POINTER :: ftsurf(:) 
  INTEGER(KIND = JPIM),POINTER :: fTVL(:)
  INTEGER(KIND = JPIM),POINTER :: fTVH(:)
  REAL(KIND = JPRB),POINTER :: fs_laiL(:)
  REAL(KIND = JPRB),POINTER :: fwc(:)
  REAL(KIND = JPRB),POINTER :: fsand(:)
  REAL(KIND = JPRB),POINTER :: fclay(:)
  REAL(KIND = JPRB),POINTER :: frho_b(:)
  REAL(KIND = JPRB),POINTER :: fp(:)
  REAL(KIND = JPRB),POINTER :: falpha(:)
  REAL(KIND = JPRB),POINTER :: fwp(:)
  REAL(KIND = JPRB),POINTER :: fsal_wat(:)
  REAL(KIND = JPRB),POINTER :: fwater(:)
  REAL(KIND = JPRB),POINTER :: fh(:)
  REAL(KIND = JPRB),POINTER :: ftau_atm(:)
!  INTEGER(KIND = JPIM)      :: JJ

#include "vegtable.h"
#include "cmem_atm.h"

! 0.0 Define local variables (for structure type):
!----------------------------
! Soil
   rho_s    = cmem_var % soils % rho_s
   sal_sea  = cmem_var % soils % sal_sea
   sal_soil = cmem_var % soils % sal_soil
! General fields
      ftair => cmem_var % ftair
     ftb_au => cmem_var % ftb_au  
     ftb_ad => cmem_var % ftb_ad  
     ftfrac => cmem_var % ftfrac  
     fNrh_L => cmem_var % fNrh_L
     fNrh_H => cmem_var % fNrh_H
     fNrv_L => cmem_var % fNrv_L
     fNrv_H => cmem_var % fNrv_H
       ftth => cmem_var % ftth
       fttv => cmem_var % fttv
    fw_effL => cmem_var % fw_effL
    fw_effH => cmem_var % fw_effH
   fhrmodel => cmem_var % fhrmodel
    fwc_veg => cmem_var % fwc_veg 
         fb => cmem_var % fb 
      ftauN => cmem_var % ftauN
     ftsurf => cmem_var % ftsurf 
       fTVL => cmem_var % fTVL
       fTVH => cmem_var % fTVH
    fs_laiL => cmem_var % fs_laiL
        fwc => cmem_var % fwc 
      fsand => cmem_var % fsand 
      fclay => cmem_var % fclay
     frho_b => cmem_var % frho_b
         fp => cmem_var % fp 
     falpha => cmem_var % falpha
        fwp => cmem_var % fwp
   fsal_wat => cmem_var % fsal_wat
     fwater => cmem_var % fwater
         fh => cmem_var % fh 
   ftau_atm => cmem_var % ftau_atm 
!         JJ =  cmem_var % JJ

!------------------------------------------------------------------------------
! 1. ATMOSPHERIC MODULE
! ---------------------------------------------------------------------------


CALL CMEM_ATM (cmem_var, kproma)


! ---------------------------------------------------------------------------
! 2. Initialize vegetation parameters (tauN/wc_veg relation)
! ---------------------------------------------------------------------------


CALL VEGTABLE (RVLAI,RVCOV,RVTV,b,VWC,b1,b2,b3,ZNrh,ZNrv,Ztth,Zttv,Zhr,Zw_eff) 
    

  
! 2.3 Low and High Vegetation water content (Kirdyashev, Wegmuller, Jackson)

fwc_veg(:,1)= 0.5 * fs_laiL(:)
fwc_veg(:,2)= VWC(fTVH(:))

fw_effL(:,1) = 0.05
fw_effL(:,2) = 0.05
fw_effH(:,1) = 0.05
fw_effH(:,2) = 0.05
 
SELECT CASE (CIVEG)

   CASE ('Jackson')
   ! 2.4 b parameter for vegetation model (Jackson)
      
      fb(:,1)= b(fTVL(:))
      fb(:,2)= b(fTVH(:))       
  
   CASE ('Wigneron')
   ! 2.5 b1 and b2 parameters used to compute taunadir (Wigneron 2007)
 
      ftauN(:,1) = b1(fTVL(:)) * fs_laiL(:) + b2(fTVL(:)) 
      ftauN(:,2) = b3(fTVH(:))  ! for high veg cste value assigned

   ! 2.6 tth and ttv function of vegetation type (Wigneron 2007)

     ftth(:,1) = Ztth(fTVL(:))
     ftth(:,2) = Ztth(fTVH(:))

     fttv(:,1) = Zttv(fTVL(:))
     fttv(:,2) = Zttv(fTVH(:))
    
   ! 2.7  Wigneron et al. (2007) single diffusion albedo
    
     fw_effL(:,1) = Zw_eff(fTVL(:),1)
     fw_effL(:,2) = Zw_eff(fTVL(:),2)
     fw_effH(:,1) = Zw_eff(fTVH(:),1)
     fw_effH(:,2) = Zw_eff(fTVH(:),2)

END SELECT 


! ---------------------------------------------------------------------------
! 3.  Initialize soil characteristics
! ---------------------------------------------------------------------------

! 3.0 rougness parameters (Wigneron 2007)

! fNrh and fNrv read from vegtable and then transmitted to CMEM_main 

fNrh_L(:) = ZNrh(fTVL(:)) 
fNrh_H(:) = ZNrh(fTVH(:)) 

fNrv_L(:) = ZNrv(fTVL(:)) 
fNrv_H(:) = ZNrv(fTVH(:)) 


! 3.1 bulk density

frho_b(:)= (fsand(:)*1.6_JPRB +  fclay(:)*1.1_JPRB + (100._JPRB-fsand(:)-fclay(:))*1.2_JPRB)/100._JPRB
! for LMEB convergence
! frho_b(:)= 1.4


! 3.2 porosity

fp(:)= frho_b(:)/rho_s


! 3.3 Wilting point, for Wang dielectric model

fwp(:) = 0.06774_JPRB - 0.00064_JPRB * fsand(:) + 0.00478_JPRB * fclay(:)

! 3.4 alpha, for conductivity loss in Wang dielectric model

SELECT CASE ( fghz > 2.5_JPRB )
      CASE ( .TRUE. )
        falpha(:)=0._JPRB
      CASE ( .FALSE. )
        falpha(:)=100._JPRB * fWP(:)
        WHERE ( falpha(:) > 26._JPRB) falpha(:)=26._JPRB
END SELECT


! ---------------------------------------------------------------------------
! 4. Water salinity
! ---------------------------------------------------------------------------

WHERE ( fwater(:) < 0.5 )  fsal_wat(:) = sal_soil
WHERE ( fwater(:) >= 0.5 )  fsal_wat(:) = sal_sea
!
!
! ---------------------------------------------------------------------------
! 5. Roughness factor H [cm] global variable, now constant
! ---------------------------------------------------------------------------
!
SELECT CASE (CIRGHR)
  CASE ( 'No' )
    fh(:) = 0._JPRB
    fhrmodel(:,:) = 0._JPRB
  CASE ( 'Choudhury' )
    fh(:) = (2._JPRB * kcm * ip_rgh_surf) ** 2._JPRB
    fhrmodel(:,1) = fh(:)  ! on low veg
    fhrmodel(:,2) = fh(:)  ! on high veg
     fNrh_L(:) = 0.0_JPRB 
     fNrh_H(:) = 0.0_JPRB 
     fNrv_L(:) = 0.0_JPRB 
     fNrv_H(:) = 0.0_JPRB 
  CASE ( 'Wsimple' )   !    Wigneron et al., 2001  
    xlc = 6._JPRB
    fh(:) = 1.3972_JPRB* ( ip_rgh_surf / xlc ) ** 0.5879_JPRB
    fhrmodel(:,1) = fh(:)  ! on low veg
    fhrmodel(:,2) = fh(:)  ! on high veg
     fNrh_L(:) = 0.0_JPRB 
     fNrh_H(:) = 0.0_JPRB 
     fNrv_L(:) = 0.0_JPRB 
     fNrv_H(:) = 0.0_JPRB 
  CASE ( 'Wegmueller' )
    fh(:) = kcm * ip_rgh_surf
    fhrmodel(:,1) = fh(:)  ! on low veg
    fhrmodel(:,2) = fh(:)  ! on high veg
  CASE ( 'Wtexture' )  !    Wigneron et al., 2001
    !   hr : standard deviation of surface height (cm)
    hr_min = 0.05_JPRB
    hr = 0.10_JPRB
    wt(:) = 0.49_JPRB * fwp(:) + 0.165_JPRB
    fc(:) = wt + 0.10_JPRB * fclay(:) / 100._JPRB
    fh(:) = hr_min
    WHERE ( fc(:) == wt(:) )  fc(:) = wt(:) + 0.000001_JPRB ! Avoid to fail when dividing by zero at sea points
    WHERE ( fwc(:) < fc(:) )  fh(:) = hr - (hr-hr_min)*((fwc(:)-wt(:))/(fc(:)-wt(:)))
    WHERE ( fwc(:) < wt(:) )  fh(:) = hr
    fhrmodel(:,1) = fh(:)  ! on low veg
    fhrmodel(:,2) = fh(:)  ! on high veg 
  CASE ( 'Wigneron' )   !    Wigneron et al., 2007; Saleh et al., 2006 
     fhrmodel(:,1) = Zhr(fTVL(:))
     fhrmodel(:,2) = Zhr(fTVH(:))
     WHERE ( fTVL(:) == 4_JPIM )  fhrmodel(:,1) = 1.3_JPRB - 1.13_JPRB *  fwc(:)
     WHERE ( fTVL(:) == 5_JPIM )  fhrmodel(:,1) = 1.3_JPRB - 1.13_JPRB *  fwc(:)

END SELECT
        
       
WHERE ( ftsurf(:)-tfreeze < -5._JPRB ) fhrmodel(:,1) = 0._JPRB
WHERE ( ftsurf(:)-tfreeze < -5._JPRB ) fhrmodel(:,2) = 0._JPRB
WHERE ( ftfrac(:,7) >  0.99999_JPRB )  fhrmodel(:,1) = 0._JPRB 
WHERE ( ftfrac(:,7) >  0.99999_JPRB )  fhrmodel(:,2) = 0._JPRB 
 

IF (LGPRINT) WRITE(NULOUT,*) 'Roughness parameter h', fhrmodel(1,:)

! Return local value to structure-type:
!----------------------------
! Soil (value is unchanged)
    !cmem_var % soils % rho_s    = rho_s
    !cmem_var % soils % sal_sea  = sal_sea
    !cmem_var % soils % sal_soil = sal_soil

!    cmem_var % JJ = JJ

       
END SUBROUTINE CMEM_INIT

