SUBROUTINE NEURAL_SIMULATOR(KCHAN,&
 & P_W,P_INP_MOY,P_INP_STD,OUT_MOY,OUT_STD,&
 & P_JAC_MOY,P_JAC_STD,&
 & PBIAS)  

! Purpose :
! -------
! Run Neural Network Learning or Calculating Process

! Interface :
! ---------
! P_W             : NN Weights (1D)             -> Input
! P_INP_MOY       : Mean of each Input 
! P_INP_STD       : Standard Deviation of each Input
! OUT_MOY         : Mean of Output
! OUT_STD         : Standard Deviation of Output
! P_JAC_MOY       : Mean of Jacobian of Output w/r to Inputs
! P_JAC_STD         : Std Dev of Jacobian of Output w/r to Inputs
! PBIAS           : Bias Correction             -> Output

! Externals :
! ---------
! PCA_CALC
! FORWARD_BACKWARD_PROP
! M1QN3
! FORWARD_BACKWARD_PROP 
! CONV1D_2_2D
! CONV2D_2_1D

! Method :
! ------

! Reference :
! ---------

! Author :
! ------
! 17-March-2004  Thomas Auligne         *METEO-FRANCE*
!                credits to Philip Brierley & Fred Chevallier

! Modifications :
! -------------

! ---------------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMNNE, ONLY    : NINPPB, NHIDDEN, NDIM,&
 & NO_OF_EPOCHS, SCAL, SELECTINP,&
 & LNNLEARN, LNNREAD, LNNPCA, LNNSELECT, LNNJAC, LNNOUT, LNNM1QN3,&
 & EIG_VEC,&
 & TRAININP, TRAINOUT, OUTPRED,&
 & NPATS, GINP  

IMPLICIT NONE

!! declare parameters !!
INTEGER(KIND=JPIM),INTENT(IN)    :: KCHAN 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_W(NINPPB*NHIDDEN+(NHIDDEN+1)) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_INP_MOY(NINPPB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_INP_STD(NINPPB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: OUT_MOY 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: OUT_STD 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_JAC_MOY(NINPPB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_JAC_STD(NINPPB-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBIAS(NPATS) 

!! local declarations !!
REAL(KIND=JPRB),ALLOCATABLE :: Z_GW(:)
INTEGER(KIND=JPIM)          :: I,indic, ITER
REAL(KIND=JPRB)             :: ZERROR

!! local declarations for M1QN3 !!
INTEGER(KIND=JPIM)          :: iz(5), I_NRZ, impres, io, I_MODE, I_NSIM
REAL(KIND=JPRB)             :: Z_DXMIN, Z_DF1, Z_EPSG
REAL(KIND=JPRB),ALLOCATABLE :: Z_RZ(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
EXTERNAL euclid,ctonb,ctcab

#include "forward_backward_prop.intfb.h"
#include "gradient_descent.intfb.h"
#include "pca_calc.intfb.h"
 
IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR',0,ZHOOK_HANDLE)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! create normalized training inputs and outputs --> Principal Component Analysis of inputs !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
IF (.NOT.LNNREAD) THEN                  !! calculate parameters for normalisation (moy,std) !!
  DO I=1,NINPPB-1
    CALL STATS(NPATS,TRAININP(:,I),P_INP_MOY(I),P_INP_STD(I))
  ENDDO
  CALL STATS(NPATS,TRAINOUT(:),OUT_MOY,OUT_STD)
  IF (LNNPCA) CALL PCA_CALC(TRAININP(:,:NINPPB-1))
ENDIF

DO I=1,NINPPB-1
  CALL NORMALIZE(TRAININP(:,I),P_INP_MOY(I),P_INP_STD(I),SCAL)
ENDDO
CALL NORMALIZE(TRAINOUT(:),OUT_MOY,OUT_STD,SCAL)

IF (LNNPCA) TRAININP(:,:NINPPB-1)=MATMUL(TRAININP(:,:NINPPB-1),EIG_VEC)
TRAININP(:,NINPPB)  = 1.                !! create input bias

IF (LNNSELECT) CALL SELECT_INP(P_W,SELECTINP,P_JAC_STD)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! set local array dimensions !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
ALLOCATE(Z_GW(NDIM))                        
ALLOCATE(OUTPRED(NPATS))

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!      START  TRAINING    !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
IF (LNNLEARN) THEN                    
        
  IF (LNNM1QN3) THEN
!!     Initialisation for M1QN3
 ! Calculate network output (forward propagation) and gradient (back propagation)
    CALL FORWARD_BACKWARD_PROP(indic,NDIM,P_W,ZERROR,Z_GW,1)

    Z_DXMIN=1.e-20
    Z_DF1=0.001*ZERROR
    Z_EPSG=1.e-6
    impres=1
    io=66
    I_MODE=0
    ITER=NO_OF_EPOCHS
    I_NSIM=NO_OF_EPOCHS+5
    I_NRZ=10*NDIM   ! dimension of working array
    ALLOCATE(Z_RZ(I_NRZ))

!!     Minimisation     

    CALL M1QN3(FORWARD_BACKWARD_PROP,euclid,ctonb,ctcab,NDIM,P_W,ZERROR,Z_GW,Z_DXMIN,Z_DF1, &
     & Z_EPSG,impres,io,I_MODE,ITER,I_NSIM,iz,Z_RZ,I_NRZ)  

    DEALLOCATE(Z_RZ)  

  ELSE
    CALL GRADIENT_DESCENT(NO_OF_EPOCHS,P_W,Z_GW) 
  ENDIF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!      END OF TRAINING    !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
ELSE
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!    RUN NEURAL NETWORK   !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Calculate network output 
ITER=0
CALL FORWARD_BACKWARD_PROP(indic,NDIM,P_W,ZERROR,Z_GW,ITER)
  
ENDIF

!!!!!!!!!!!!!!!!!!!!
!!      OUTPUT    !!
!!!!!!!!!!!!!!!!!!!!
PBIAS(1:NPATS)=OUT_MOY+OUTPRED(1:NPATS)*OUT_STD/SCAL      !! Bias is calculated in denormalized space

IF (LNNJAC) THEN
  DO I=1,NINPPB-1
    CALL STATS(NPATS,GINP(I,:),P_JAC_MOY(I),P_JAC_STD(I))
  ENDDO
ENDIF

!! Print output to check network performance !!
IF (LNNOUT) THEN
  ZERROR=SUM((TRAINOUT(:NPATS)-OUTPRED(:NPATS))**2)
  ZERROR=(SQRT(ZERROR/NPATS)*OUT_STD/SCAL)
  PRINT*,'CHANNEL ',KCHAN,'->',NPATS,' patterns',NINPPB-1,'selected inputs',' ->RMS = ',ZERROR,&
         ' (',ITER,' iterations)'
ENDIF

!! deallocate arrays !!
DEALLOCATE(Z_GW,OUTPRED)
IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR',1,ZHOOK_HANDLE)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!      END OF PROGRAM     !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

CONTAINS

!xxxxxxxxxxxxxxxxxxxxxxxx
SUBROUTINE NORMALIZE(PDATA,MOY,STD,P_SCAL)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
REAL(KIND=JPRB),INTENT(IN)   :: MOY, STD, P_SCAL
REAL(KIND=JPRB),INTENT(INOUT):: PDATA(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR:NORMALIZE',0,ZHOOK_HANDLE)
PDATA=P_SCAL*(PDATA-MOY)
IF (STD > 0) PDATA=PDATA/STD
IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR:NORMALIZE',1,ZHOOK_HANDLE)
END SUBROUTINE NORMALIZE

!xxxxxxxxxxxxxxxxxxxxxxxx
SUBROUTINE SELECT_INP(PW,PSELECTINP,PJAC_STD)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMNNE, ONLY            : NINPPB, NHIDDEN, NPATS, NDIM
REAL(KIND=JPRB),INTENT(IN)    :: PSELECTINP, PJAC_STD(NINPPB-1)
REAL(KIND=JPRB),INTENT(INOUT) :: PW(NDIM)
REAL(KIND=JPRB)               :: ZWIH(NINPPB,NHIDDEN),ZWHO(NHIDDEN+1)  !input-hidden and hidden-output weights
INTEGER(KIND=JPIM)            :: I
REAL(KIND=JPRB)               :: ZJAC_STD_MAX
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR:SELECT_INP',0,ZHOOK_HANDLE)
ZJAC_STD_MAX = MAXVAL(PJAC_STD(:))

CALL CONV1D_2_2D(PW,ZWIH,ZWHO)
DO I=1,NHIDDEN
  WHERE (PJAC_STD(:) < PSELECTINP*ZJAC_STD_MAX) ZWIH(:NINPPB-1,I) = 0.
ENDDO
CALL CONV2D_2_1D(ZWIH,ZWHO,PW)
IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR:SELECT_INP',1,ZHOOK_HANDLE)
END SUBROUTINE SELECT_INP

!xxxxxxxxxxxxxxxxxxxxxxxxx
SUBROUTINE STATS(K_IDAT,P_DATA,P_MOY,P_STD)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
INTEGER(KIND=JPIM),INTENT(IN) :: K_IDAT
REAL(KIND=JPRB),   INTENT(IN) :: P_DATA(K_IDAT)
REAL(KIND=JPRB),  INTENT(OUT) :: P_MOY,P_STD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR:STATS',0,ZHOOK_HANDLE)
P_MOY=SUM(P_DATA)/K_IDAT
P_STD=(SUM(P_DATA*P_DATA)/K_IDAT)-P_MOY**2
P_STD=SQRT(P_STD)
IF (LHOOK) CALL DR_HOOK('NEURAL_SIMULATOR:STATS',1,ZHOOK_HANDLE)
!STD=MAX(MOY-MINVAL(DATA),MAXVAL(DATA)-MOY)
END SUBROUTINE STATS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
END SUBROUTINE NEURAL_SIMULATOR !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
