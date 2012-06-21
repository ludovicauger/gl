SUBROUTINE gpscalc_refracAD(K_NLEV,        &
 & pres,       &
 & pres_hat, &
 & P_TEMP,       &
 & P_TEMP_HAT,  &
 & P_Q,          &
 & P_Q_HAT,    &
 & P_REFRAC_HAT)  
 
!**** *gpscalc_refracAD* - part of the GPSRO observation operator.
!
!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the refractivity values on the model levels :

!**   INTERFACE
!     ---------
!
!     CALL gpscalc_refracAD
!     (K_NLEV,pres,pres_prime,P_TEMP,P_TEMP_HAT,P_Q,P_Q_HAT,P_REFRAC_HAT)  
!     WHERE K_NLEV         = number of full model levels
!           pres           = pressure on the full model levels
!           pres_hat       = Adjoint pressure on the full model levels
!           P_TEMP         = temperature on the full model levels
!           P_TEMP_HAT     = Adjoint temperature on the full model levels
!           P_Q            = specific humidity on full model levels
!           P_Q_HAT        = Adjoint  specific humidity on full model levels
!           P_REFRAC_HAT   = Adjoint refractivity on full model levels 
!
!
!     gpscalc_refracAD is called from gpsro_ad

!**   METHOD
!     ------
!    
!     1) calculate the dry and wet refractivity terms and add them. 
!    

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------

               
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST, ONLY : rmv,   &
 & rmd       

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: K_NLEV                 ! number of model levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES(K_NLEV)           ! pressure on model levels 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRES_HAT(K_NLEV)       ! Adjoint pressure on model levels 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP(K_NLEV)         ! temperataure on model levels
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_TEMP_HAT(K_NLEV)     ! Adjoint temperataure on model levels 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_Q(K_NLEV)            ! specific humidity on model levels 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_Q_HAT(K_NLEV)        ! Adjoint specific humidity values on model levels
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_REFRAC_HAT(K_NLEV)   ! Adjoint refracivity values on model levels
! local variables

REAL(KIND=JPRB), PARAMETER :: z_aval = 0.776_JPRB
REAL(KIND=JPRB), PARAMETER :: z_bval = 3.73E3_JPRB
INTEGER(KIND=JPIM) :: i                      ! counter
REAL(KIND=JPRB)    :: Z_NDRY,Z_NWET          ! dry and wet refractivity
REAL(KIND=JPRB)    :: Z_NDRY_HAT,Z_NWET_HAT  ! Adjoint "
REAL(KIND=JPRB)    :: Z_EPS                  ! ratio of vapour/dry molecular weights   
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! initialise local adjoint variables

IF (LHOOK) CALL DR_HOOK('GPSCALC_REFRACAD',0,ZHOOK_HANDLE)
Z_NDRY_HAT = 0.0_JPRB
Z_NWET_HAT = 0.0_JPRB

! set the ratio of molecular weights (vapour/dry)

Z_EPS = rmv/rmd

DO i = K_NLEV,1,-1  

! forward variables used in adjoint code 

  Z_NDRY = z_aval*pres(i)/P_TEMP(i)
   
  Z_NWET = z_bval*pres(i)*P_Q(i)/ &
   & (P_TEMP(i)*P_TEMP(i)*(Z_EPS+(1.0_JPRB - Z_EPS)*P_Q(i)))  

! adjoint code
            
  Z_NDRY_HAT = Z_NDRY_HAT + P_REFRAC_HAT(i)
  Z_NWET_HAT = Z_NWET_HAT + P_REFRAC_HAT(i)
  P_REFRAC_HAT(i) = 0.0_JPRB

  pres_hat(i) = pres_hat(i) + Z_NWET/pres(i)         *Z_NWET_HAT
  P_TEMP_HAT(i) = P_TEMP_HAT(i) - 2.0_JPRB*Z_NWET/P_TEMP(i)*Z_NWET_HAT
  P_Q_HAT(i) = P_Q_HAT(i) + z_bval*pres(i)*Z_EPS/ &
   & (P_TEMP(i)*(Z_EPS+(1.0_JPRB - Z_EPS)*P_Q(i)))**2 *Z_NWET_HAT         
  Z_NWET_HAT = 0.0_JPRB
   
  pres_hat(i) = pres_hat(i) + Z_NDRY/pres(i) * Z_NDRY_HAT
  P_TEMP_HAT(i) = P_TEMP_HAT(i) - Z_NDRY/P_TEMP(i) * Z_NDRY_HAT
  Z_NDRY_HAT = 0.0_JPRB
                  
ENDDO

! should already be set to zero - but put in.

P_REFRAC_HAT(:) = 0.0_JPRB 

IF (LHOOK) CALL DR_HOOK('GPSCALC_REFRACAD',1,ZHOOK_HANDLE)

END SUBROUTINE gpscalc_refracAD
