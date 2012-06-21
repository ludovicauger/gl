SUBROUTINE FORWARD_BACKWARD_PROP(KINDIC,KDIM,P_W,PERROR,P_GW,KITER)

! Purpose :
! -------
! Core of Neural Network Learning & Calculating process

! Interface :
! ---------
! KINDIC
! KDIM           : Dimension of Weights (1D)
! P_W            : NN Weights (1D)             -> Input
! PERROR         : Fitness Error
!                  in this case the fitness function is the squared errors
!                  with "Weight Smoothing" regularization (jacobian w/r input smoothing)
! P_GW           : Gradient of NN Weights (1D) -> Output
! KITER          : Iteration number

! Externals :
! ---------
! CONV1D_2_2D
! CONV2D_2_1D

! Method :
! ------

! Reference :
! ---------
! Filip Aires et al. 1999
! The "Weight Smoothing" Regularization of MLP for Jacobian Stabilization

! Author :
! ------
! 17-March-2004  Thomas Auligne         *METEO-FRANCE*

! Modifications :
! -------------

! ---------------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMNNE, ONLY            : NINPPB, NHIDDEN, EIG_VEC, NU, NU2, LISS,&
                            & TRAININP, TRAINOUT, OUTPRED,&
                            & NPATS, GINP,&
                            & LNNPCA, LNNLEARN  ,LNNJAC
IMPLICIT NONE

!! Parameters !!
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM)               :: KINDIC ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_W(KDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERROR 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_GW(KDIM) 
INTEGER(KIND=JPIM)               :: KITER ! Argument NOT used
!! Local arrays !!
REAL(KIND=JPRB) :: Z_WIH(NINPPB,NHIDDEN),Z_WHO(NHIDDEN+1)  !input-hidden and hidden-output weights
REAL(KIND=JPRB) :: Z_GWIH(NINPPB,NHIDDEN),Z_GWHO(NHIDDEN+1)!input-hidden and hidden-output gradients
REAL(KIND=JPRB) :: Z_HVAL(NHIDDEN+1)                       !hidden neuron outputs
REAL(KIND=JPRB) :: Z_INPUTS_THIS_PAT(NINPPB)               !pattern being presented
REAL(KIND=JPRB) :: Z_DUMMY1(1,NHIDDEN)                     !dummy matrix
REAL(KIND=JPRB) :: Z_DUMMY2(NINPPB,1)                      !dummy matrix
!! Local variables !!
INTEGER(KIND=JPIM) :: I, II, J
REAL(KIND=JPRB)    :: Z_OUTPUT_THIS_PAT, Z_ER_THIS_PAT, ZB(NINPPB-1,NINPPB-1), ZWWIH(-3:NINPPB+3,NHIDDEN)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

        !! initialisations
IF (LHOOK) CALL DR_HOOK('FORWARD_BACKWARD_PROP',0,ZHOOK_HANDLE)
Z_GWHO=0.
Z_GWIH=0.
GINP=0.
PERROR=0.                                  ! in this case the fitness function is the squared errors
                                           ! with "Weight Smoothing" regularization (jacobian w/r input smoothing)
CALL CONV1D_2_2D(P_W,Z_WIH,Z_WHO)

DO I=1,NPATS                        ! loop over all patterns
  Z_INPUTS_THIS_PAT(:)=TRAININP(I,:NINPPB)
  Z_OUTPUT_THIS_PAT=TRAINOUT(I)

         !! calculate the network output   ! (forward propagation)
  Z_HVAL=TANH(MATMUL(TRANSPOSE(Z_WIH),Z_INPUTS_THIS_PAT)) ! inputs weights ; tanh activation function
  Z_HVAL(NHIDDEN+1)=1                                     ! acts as output bias
  OUTPRED(I)=SUM(Z_WHO*Z_HVAL)                            ! model output
  Z_ER_THIS_PAT=(OUTPRED(I)-Z_OUTPUT_THIS_PAT)            ! model error

  Z_DUMMY2(:,1)=Z_INPUTS_THIS_PAT(:)
  Z_DUMMY1(1,:)=Z_ER_THIS_PAT*Z_WHO*(1-(Z_HVAL**2.00))

  IF (LNNJAC) THEN
    GINP(:,I)=RESHAPE(MATMUL(Z_WIH,TRANSPOSE(Z_DUMMY1)),(/NINPPB/))
    IF (LNNPCA) GINP(:,I)=MATMUL(TRANSPOSE(EIG_VEC),GINP(:,I))
  ENDIF

  IF (LNNLEARN) THEN
         !! gradient for weights hidden - output !! (backward propagation)
    Z_GWHO=Z_GWHO+Z_HVAL*Z_ER_THIS_PAT
    Z_GWHO=Z_GWHO + NU*Z_WHO

         !! gradient for weights input - hidden  !!
    Z_GWIH=Z_GWIH+MATMUL(Z_DUMMY2,Z_DUMMY1)

    DO J=1,SIZE(LISS)-1
      ZWWIH=0.
      ZB=0.
      DO II=LISS(J),LISS(J+1)-1
        ZWWIH(II,:)=Z_WIH(II,:)
        Z_GWIH(II,:)=Z_GWIH(II,:)+NU*NU2*(-ZWWIH(II-3,:)+6*ZWWIH(II-2,:)-15*ZWWIH(II-1,:) &
          &                      +20*ZWWIH(II,:)-15*ZWWIH(II+1,:)+6*ZWWIH(II+2,:)-ZWWIH(II+3,:))
        ZB(II,II)=-1.
        IF (II <= NINPPB-2) ZB(II,II+1)=3.
        IF (II <= NINPPB-3) ZB(II,II+2)=-3.
        IF (II <= NINPPB-4) ZB(II,II+3)=1.
      ENDDO
      PERROR=PERROR + 0.5*NU*NU2* &
      & SUM(MATMUL(ZB(LISS(J):LISS(J+1)-1,LISS(J):LISS(J+1)-1),Z_WIH(LISS(J):LISS(J+1)-1,:))**2)
    ENDDO
    PERROR=PERROR + 0.5*(Z_ER_THIS_PAT**2)
    PERROR=PERROR + 0.5*NU*SUM(Z_WHO**2)
  ENDIF

ENDDO    !! (I) one more epoch done

PERROR=PERROR/NPATS                                       ! Mean error over all patterns
Z_GWHO=Z_GWHO/NPATS                                       ! Mean gradient toward weights hidden->out
Z_GWIH=Z_GWIH/NPATS                                       ! Mean gradient toward weights in -> hidden

CALL CONV2D_2_1D(Z_GWIH,Z_GWHO,P_GW)
IF (LHOOK) CALL DR_HOOK('FORWARD_BACKWARD_PROP',1,ZHOOK_HANDLE)

END SUBROUTINE FORWARD_BACKWARD_PROP
