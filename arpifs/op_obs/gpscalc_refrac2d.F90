SUBROUTINE GPSCALC_REFRAC2D(KLEV,  &
 & KHORIZ, &
 & PRES, &
 & P_TEMP, &
 & P_Q,    &
 & PZ_DRY,    &
 & PZ_WET,   &  
 & P_REFRAC)  

!**** *gpscalc_refrac* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the refractivity values on the model levels :

!**   INTERFACE
!     ---------

!     CALL gpscalc_refrac(KLEV,pres,P_TEMP,P_Q,P_REFRAC)  
!     WHERE KLEV   =  number of full model levels
!           pres     =  pressure on the full model levels
!           P_TEMP   =  temperature on the full model levels
!           P_Q      =  specific humidity on full model levels
!           P_REFRAC =  refractivity on full model levels 


!     gpscalc_refrac is called from gpsro_op and gpsro_ad

!**   METHOD
!     ------
!     1) calculate the dry and wey refractivity terms and add them. 

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------

               
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS, ONLY : RMDI

USE YOMCST, ONLY : RMV, &
 & RMD   

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_Q(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_DRY(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_WET(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC(KLEV,KHORIZ) 

! local variables

REAL(KIND=JPRB), PARAMETER :: Z_AVAL = 0.77643_JPRB
REAL(KIND=JPRB), PARAMETER :: Z_BVAL = 3.75463E3_JPRB
REAL(KIND=JPRB), PARAMETER :: Z_CVAL = 0.712952_JPRB

INTEGER(KIND=JPIM) :: I,J              ! counters
REAL(KIND=JPRB)    :: Z_NDRY,Z_NWET    ! dry and wet refractivity
REAL(KIND=JPRB)    :: Z_EPS            ! ratio of water vapour/ dry molecular weights   
REAL(KIND=JPRB)    :: Z_PW             ! water vapour pressure 
REAL(KIND=JPRB)    :: Z_PD 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! set the ratio of molecular weights (vapour/dry)

IF (LHOOK) CALL DR_HOOK('GPSCALC_REFRAC2D',0,ZHOOK_HANDLE)
Z_EPS = RMV/RMD

! initialise the refractivity to missing

P_REFRAC(:,:)  = RMDI

DO J = 1, KHORIZ

   DO I = 1, KLEV

      Z_PW = PRES(I,J)*P_Q(I,J)/(Z_EPS+(1.0_JPRB-Z_EPS)*P_Q(I,J))

      Z_PD = PRES(I,J) - Z_PW
  
      Z_NDRY = Z_AVAL*Z_PD/P_TEMP(I,J)
   
      Z_NWET = Z_PW/P_TEMP(I,J)*(Z_BVAL/P_TEMP(I,J)+ Z_CVAL)  
   
      P_REFRAC(I,J) = Z_NDRY*PZ_DRY(I,J) + Z_NWET*PZ_WET(I,J)
           
   ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_REFRAC2D',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_REFRAC2D
