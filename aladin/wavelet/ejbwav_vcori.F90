SUBROUTINE EJBWAV_VCORI

!     Purpose.
!     --------
!      Apply (complex) vertical correlation matrices in LAM wavelet space 

!     Method :
!     --------
!     The control vector is vertically stratified.
!     The input data structure is real 
!     but here we really have to use complex arithmetic.
!     So we work wit hreal and imaginary parts.

!     If M is the complex matrix of (mean) eigenvectors for location (x,y),
!     with local eigenvalues E (which are real), then we calculate
!      X ->  M*.E.M.X
!     where M* signifies transpose(conj(M))
!     Clearly, this is a self-adjoint operation.

!     Explicit arguments :
!     --------------------

!     Author.
!     -------
!      Alex Deckmyn 

!     Modifications.
!     --------------
!      01-Oct-2008     Original
!     ------------------------------------------------------------------

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN    ,ONLY : NULOUT
USE YOMDIM    ,ONLY : NFLEVG
USE YEMWAVELET,ONLY : WAV_CV_VER   , NWAVDIMY    , NWAVLATS, NBLOCKXY, &
                    & WAV_B_EIGVAL , WAV_B_EIGVEC, &
                    & WAV_CV_VER_3D, WAV_CV_VER_3DSP, &
                    & WAV_B_EIGVEC_3D, WAV_B_EIGVAL_3D

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)              :: JX,JY,JB,JF
REAL(KIND=JPRB), ALLOCATABLE :: ZCI(:),ZCR(:),ZMR(:,:),ZMI(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_VCORI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '---- EJBWAV_VCORI: inverse vertical correlations'
WRITE(NULOUT,*) '--------> PRETEST: MIN MAX= ',MINVAL(WAV_CV_VER_3D),MAXVAL(WAV_CV_VER_3D)
WRITE(NULOUT,*) '--------> PRETEST: MIN MAX= ',MINVAL(WAV_CV_VER_3DSP),MAXVAL(WAV_CV_VER_3DSP)

ALLOCATE(ZCR(NFLEVG),ZCI(NFLEVG))
ALLOCATE(ZMR(NFLEVG,NFLEVG),ZMI(NFLEVG,NFLEVG))
! Voricity, Divergence, Humid. are in same array,
! so we can simplify the code by looping over JF=1,2,3
DO JF=1,3 !vor,div,hum
  DO JY=1,NWAVDIMY
    DO JX=1,NWAVLATS
! need to get right vertical matrix!
      JB=NBLOCKXY(JX,JY)
! 1st orientation
      ZMR = WAV_B_EIGVEC_3D(:,:,JB,1,JF)
      ZMI = WAV_B_EIGVEC_3D(:,:,JB,2,JF)
      ZCR=MATMUL(ZMR,WAV_CV_VER_3D(:,JX,JY,1,JF))-MATMUL(ZMI,WAV_CV_VER_3D(:,JX,JY,2,JF))
      ZCI=MATMUL(ZMI,WAV_CV_VER_3D(:,JX,JY,1,JF))+MATMUL(ZMR,WAV_CV_VER_3D(:,JX,JY,2,JF))
      ZCR=WAV_B_EIGVAL_3D(:,JX,JY,1,JF)*ZCR
      ZCI=WAV_B_EIGVAL_3D(:,JX,JY,1,JF)*ZCI
      WAV_CV_VER_3D(:,JX,JY,1,JF)=MATMUL(TRANSPOSE(ZMR),ZCR)+MATMUL(TRANSPOSE(ZMI),ZCI)
      WAV_CV_VER_3D(:,JX,JY,2,JF)=-MATMUL(TRANSPOSE(ZMI),ZCR)+MATMUL(TRANSPOSE(ZMR),ZCI)
! 2nd orientation
      ZMR = WAV_B_EIGVEC_3D(:,:,JB,3,JF)
      ZMI = WAV_B_EIGVEC_3D(:,:,JB,4,JF)      
      ZCR=MATMUL(ZMR,WAV_CV_VER_3D(:,JX,JY,3,JF))-MATMUL(ZMI,WAV_CV_VER_3D(:,JX,JY,4,JF))
      ZCI=MATMUL(ZMI,WAV_CV_VER_3D(:,JX,JY,3,JF))+MATMUL(ZMR,WAV_CV_VER_3D(:,JX,JY,4,JF))
      ZCR=WAV_B_EIGVAL_3D(:,JX,JY,2,JF)*ZCR
      ZCI=WAV_B_EIGVAL_3D(:,JX,JY,2,JF)*ZCI
      WAV_CV_VER_3D(:,JX,JY,3,JF)=MATMUL(TRANSPOSE(ZMR),ZCR)+MATMUL(TRANSPOSE(ZMI),ZCI)
      WAV_CV_VER_3D(:,JX,JY,4,JF)=-MATMUL(TRANSPOSE(ZMI),ZCR)+MATMUL(TRANSPOSE(ZMR),ZCI)
    ENDDO
  ENDDO
ENDDO
DEALLOCATE(ZCR,ZCI,ZMR,ZMI)

! Temperature and surf. pressure are treated together

ALLOCATE(ZCR(NFLEVG+1),ZCI(NFLEVG+1))
ALLOCATE(ZMR(NFLEVG+1,NFLEVG+1),ZMI(NFLEVG+1,NFLEVG+1))
DO JY=1,NWAVDIMY
  DO JX=1,NWAVLATS
! need to get right vertical matrix!
    JB=NBLOCKXY(JX,JY)
! temperature & surf. pressure - 1st orientation
    ZMR = WAV_B_EIGVEC%tmpsp(:,:,JB,1)
    ZMI = WAV_B_EIGVEC%tmpsp(:,:,JB,2)
    ZCR=MATMUL(ZMR,WAV_CV_VER%tmpsp(:,JX,JY,1))-MATMUL(ZMI,WAV_CV_VER%tmpsp(:,JX,JY,2))
    ZCI=MATMUL(ZMI,WAV_CV_VER%tmpsp(:,JX,JY,1))+MATMUL(ZMR,WAV_CV_VER%tmpsp(:,JX,JY,2))
    ZCR=WAV_B_EIGVAL%tmpsp(:,JX,JY,1)*ZCR
    ZCI=WAV_B_EIGVAL%tmpsp(:,JX,JY,1)*ZCI
    WAV_CV_VER%tmpsp(:,JX,JY,1)=MATMUL(TRANSPOSE(ZMR),ZCR)+MATMUL(TRANSPOSE(ZMI),ZCI)
    WAV_CV_VER%tmpsp(:,JX,JY,2)=-MATMUL(TRANSPOSE(ZMI),ZCR)+MATMUL(TRANSPOSE(ZMR),ZCI)

! temperature & surf. pressure - 2nd orientation
    ZMR = WAV_B_EIGVEC%tmpsp(:,:,JB,3)
    ZMI = WAV_B_EIGVEC%tmpsp(:,:,JB,4)
    ZCR=MATMUL(ZMR,WAV_CV_VER%tmpsp(:,JX,JY,3))-MATMUL(ZMI,WAV_CV_VER%tmpsp(:,JX,JY,4))
    ZCI=MATMUL(ZMI,WAV_CV_VER%tmpsp(:,JX,JY,3))+MATMUL(ZMR,WAV_CV_VER%tmpsp(:,JX,JY,4))
    ZCR=WAV_B_EIGVAL%tmpsp(:,JX,JY,2)*ZCR
    ZCI=WAV_B_EIGVAL%tmpsp(:,JX,JY,2)*ZCI
    WAV_CV_VER%tmpsp(:,JX,JY,3)=MATMUL(TRANSPOSE(ZMR),ZCR)+MATMUL(TRANSPOSE(ZMI),ZCI)
    WAV_CV_VER%tmpsp(:,JX,JY,4)=-MATMUL(TRANSPOSE(ZMI),ZCR)+MATMUL(TRANSPOSE(ZMR),ZCI)
  ENDDO
ENDDO

DEALLOCATE(ZCR,ZCI,ZMR,ZMI)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_VCORI',1,ZHOOK_HANDLE)
END SUBROUTINE EJBWAV_VCORI
