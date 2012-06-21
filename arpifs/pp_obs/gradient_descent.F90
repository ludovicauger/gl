SUBROUTINE GRADIENT_DESCENT(K_NO_OF_EPOCHS,P_W,P_GW)

! Purpose :
! -------
! Minimization function for Neural Network learning process

! Interface :
! ---------
! K_NO_OF_EPOCHS : Number of Epochs (=nb of simulation during learning process)
! P_W            : NN Weights (1D)             -> Input
! P_GW           : Gradient of NN Weights (1D) -> Output

! Externals :
! ---------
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

! Modifications :
! -------------

! ---------------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMNNE, ONLY : NINPPB, NHIDDEN, NDIM
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NO_OF_EPOCHS 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_W(NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_GW(NDIM) 
REAL(KIND=JPRB),ALLOCATABLE   :: Z_WIH(:,:),Z_WHO(:)
REAL(KIND=JPRB),ALLOCATABLE   :: Z_WIHBEST(:,:),Z_WHOBEST(:)
REAL(KIND=JPRB),ALLOCATABLE   :: Z_GWIH(:,:),Z_GWHO(:)
!! Local variables !!
INTEGER(KIND=JPIM) :: indic
REAL(KIND=JPRB)    :: Z_RMSEBEST, Z_ALR, Z_BLR, Z_RMSE
REAL(KIND=JPRB)    :: ZERROR 
INTEGER(KIND=JPIM) :: ZITER
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "forward_backward_prop.intfb.h"

!! initialisation
IF (LHOOK) CALL DR_HOOK('GRADIENT_DESCENT',0,ZHOOK_HANDLE)
ALLOCATE(Z_WIH(NINPPB,NHIDDEN))           !input-hidden weights
ALLOCATE(Z_WIHBEST(NINPPB,NHIDDEN))       !best weights
ALLOCATE(Z_WHO(NHIDDEN+1))                !hidden-output weights
ALLOCATE(Z_WHOBEST(NHIDDEN+1))            !best weights
ALLOCATE(Z_GWIH(NINPPB,NHIDDEN))          !gradient of input-hidden weights
ALLOCATE(Z_GWHO(NHIDDEN+1))               !gradient of hidden-output weights
Z_RMSEBEST=100000000                      !the best rms error, initially set high
Z_ALR=1E-01                               !learning rate for input-hidden weights
Z_BLR=1E-01                               !learning rate for hidden-output weights

CALL CONV1D_2_2D(P_W,Z_WIH,Z_WHO)
Z_WIHBEST=Z_WIH                           !record of best weights so far
Z_WHOBEST=Z_WHO                           !record of best weights so far

DO ZITER=0,K_NO_OF_EPOCHS-1

       !! Calculate network output (forward propagation) and gradient (back propagation)
  CALL FORWARD_BACKWARD_PROP(indic,NDIM,P_W,ZERROR,P_GW,ZITER)

  CALL CONV1D_2_2D(P_GW,Z_GWIH,Z_GWHO)

       !! change weights along the gradient !!
  Z_WIH=Z_WIH-Z_ALR*Z_GWIH
  Z_WHO=Z_WHO-Z_BLR*Z_GWHO

  CALL CONV2D_2_1D(Z_WIH,Z_WHO,P_W)

       !!  evaluate the 'fitness' of the network (RMS) after each epoch !!
  CALL FORWARD_BACKWARD_PROP(indic,NDIM,P_W,ZERROR,P_GW,ZITER)
  Z_RMSE=SQRT(ZERROR)                     ! root of the mean squared error

       !!  Check performance before next epoch  !!
  IF (Z_RMSE<Z_RMSEBEST) THEN             ! if the rms error has improved then
    Z_WIHBEST=Z_WIH                       ! keep the new weights
    Z_WHOBEST=Z_WHO
    Z_RMSEBEST=Z_RMSE
  ELSE                                    ! else if it has increased then
    Z_WIH=Z_WIHBEST                       ! go back to the old weights
    Z_WHO=Z_WHOBEST
  ENDIF

  CALL CONV2D_2_1D(Z_WIH,Z_WHO,P_W)

ENDDO  !! (ZITER) after all the epochs have been done !!

!! deallocate arrays !!
DEALLOCATE(Z_WIH)
DEALLOCATE(Z_WIHBEST)
DEALLOCATE(Z_WHO)
DEALLOCATE(Z_WHOBEST)
DEALLOCATE(Z_GWIH)
DEALLOCATE(Z_GWHO)
IF (LHOOK) CALL DR_HOOK('GRADIENT_DESCENT',1,ZHOOK_HANDLE)
END SUBROUTINE GRADIENT_DESCENT
