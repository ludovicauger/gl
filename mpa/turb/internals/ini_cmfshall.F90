!     ######spl
        SUBROUTINE INI_CMFSHALL
        USE PARKIND1, ONLY : JPRB
        USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!       #######################
!
!!****     *INI_CMFSHALL*  - routine to initialize the mass flux scheme 
!!                        constants.
!!
!!      PURPOSE
!!      -------
!         The purpose of this routine is to initialize the mass flux  
!       scheme constants that are stored in module MODD_CMFSHALL
!
!!      METHOD
!!      ------
!!        The constants are set to their numerical values
!!
!!      EXTERNAL
!!      --------
!!        NONE
!!
!!      IMPLICIT ARGUMENTS
!!      ------------------
!!        Module MODD_CTURB
!!
!!      REFERENCE
!!      ---------
!!
!!      AUTHOR
!!      ------
!!        S. Malardel, J. Pergaud (Meteo France)
!!
!!      MODIFICATIONS
!!      -------------
!!        S. Riette april 2011 : XALPHA and XSIGMA added
!! --------------------------------------------------------------------------
!
!*        0. DECLARATIONS
!            ------------
!
USE MODD_CMFSHALL
!
IMPLICIT NONE
!
!  ---------------------------------------------------------------------------
!
!         1. SETTING THE NUMERICAL VALUES
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INI_CMFSHALL',0,ZHOOK_HANDLE)
XALP_PERT   = 0.3  ! coefficient for the perturbation of
                   ! theta_l and r_t at the first level of 
                   ! the updraft
XABUO       = 1.   ! coefficient of the buoyancy term in the w_up equation  
XBENTR      = 1.   ! coefficient of the entrainment term in the w_up equation
XBDETR      = 0.   ! coefficient of the detrainment term in the w_up equation
XCMF        = 0.065! coefficient for the mass flux at the first level 
                                ! of the updraft (closure) 
XENTR_MF    = 0.035! entrainment constant (m/Pa) = 0.2 (m)
XCRAD_MF    = 50.  ! cloud radius in cloudy part
XENTR_DRY   = 0.55 ! coefficient for entrainment in dry part 
XDETR_DRY   = 10.  ! coefficient for detrainment in dry part
XDETR_LUP   = 1.   !  coefficient for detrainment in dry part
XKCF_MF     = 2.75 ! coefficient for cloud fraction
XKRC_MF     = 1.   ! coefficient for convective rc
XTAUSIGMF   = 600.  
XPRES_UV    = 0.5  ! coefficient for pressure term in wind mixing
!
XFRAC_UP_MAX= 0.33 ! maximum Updraft fraction
!
XALPHA_MF = 2.     ! coefficient for updraft fraction in STA2 cloud scheme
XSIGMA_MF = 20.    ! coefficient for sigma in STA2 cloud scheme
IF (LHOOK) CALL DR_HOOK('INI_CMFSHALL',1,ZHOOK_HANDLE)
END SUBROUTINE INI_CMFSHALL
