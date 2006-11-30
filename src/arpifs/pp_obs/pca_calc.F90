SUBROUTINE PCA_CALC(P_DATA)

! Purpose :
! -------
! Principal Component Analysis on Neural Network Inputs (preconditionning of NN)

! Interface :
! ---------
! P_DATA : Inputs to Neural Network Bias Correction

! Externals :
! ---------
! SSYEV (Lapack package) : eigenvectors & eigenvalues of variance/covariance matrix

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
USE YOMNNE, ONLY            : NINPPB, EIG_VEC, EIG_VAL, NPATS

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)     :: P_DATA(NPATS,NINPPB-1) 
REAL(KIND=JPRB)                   :: Z_WORK(280), Z_MOYI, Z_MOYJ, Z_COV, Z_VARI, Z_VARJ
INTEGER(KIND=JPIM)                :: I, J, IFAIL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('PCA_CALC',0,ZHOOK_HANDLE)
DO I=1,NINPPB-1
  DO J=1,NINPPB-1
    Z_MOYI=SUM(P_DATA(:,I))/NPATS
    Z_MOYJ=SUM(P_DATA(:,J))/NPATS
    Z_COV =SUM((P_DATA(:,I)-Z_MOYI)*(P_DATA(:,J)-Z_MOYJ))/NPATS ! Covariance
    Z_VARI=SUM((P_DATA(:,I)-Z_MOYI)*(P_DATA(:,I)-Z_MOYI))/NPATS ! Variance
    Z_VARJ=SUM((P_DATA(:,J)-Z_MOYJ)*(P_DATA(:,J)-Z_MOYJ))/NPATS ! Variance
    IF (Z_VARI*Z_VARJ /= 0) THEN
      EIG_VEC(I,J)=Z_COV/SQRT(Z_VARI*Z_VARJ)                    ! correlation, not eigenvector yet
    ELSE
      EIG_VEC(I,J)=1
    ENDIF
  ENDDO
ENDDO

CALL SSYEV('V','U',NINPPB-1,EIG_VEC,NINPPB-1,EIG_VAL,Z_WORK,280,IFAIL)
IF (LHOOK) CALL DR_HOOK('PCA_CALC',1,ZHOOK_HANDLE)

END SUBROUTINE PCA_CALC

