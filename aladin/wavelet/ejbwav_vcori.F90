SUBROUTINE EJBWAV_VCORI(YDDIMV)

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
!      13-Sep-2010     A. Deckmyn : corrections
!      19-May-2011     OOPS
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN    ,ONLY : NULOUT
USE YOMJG     ,ONLY : JB_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(IN) :: YDDIMV
INTEGER(KIND=JPIM)              :: JX,JY,JB,JF
REAL(KIND=JPRB), ALLOCATABLE :: ZCI(:),ZCR(:),ZMR(:,:),ZMI(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJBWAV_VCORI',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) '---- EJBWAV_VCORI: inverse vertical correlations'
WRITE(NULOUT,*) '--------> PRETEST: MIN MAX= ',&
     & MINVAL(JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D),&
     & MAXVAL(JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D)
WRITE(NULOUT,*) '--------> PRETEST: MIN MAX= ',&
     & MINVAL(JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3DSP),&
     & MAXVAL(JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3DSP)

ALLOCATE(ZCR(NFLEVG),ZCI(NFLEVG))
ALLOCATE(ZMR(NFLEVG,NFLEVG),ZMI(NFLEVG,NFLEVG))
! Voricity, Divergence, Humid. are in same array,
! so we can simplify the code by looping over JF=1,2,3
DO JF=1,3 !vor,div,hum
  DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
    DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
! need to get right vertical matrix!
      JB=JB_STRUCT%LAMWAVELET_INFO%NBLOCKXY(JX,JY)
! 1st orientation
      ZMR = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%DATA_3D(:,:,JB,1,JF)
      ZMI = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%DATA_3D(:,:,JB,2,JF)
      ZCR = MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,1,JF)) + &
     & MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,2,JF))
      ZCI =-MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,1,JF)) + &
     & MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,2,JF))
      ZCR=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%DATA_3D(:,JX,JY,1,JF)*ZCR
      ZCI=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%DATA_3D(:,JX,JY,1,JF)*ZCI
      JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,1,JF) = & 
     & MATMUL(ZMR,ZCR) - MATMUL(ZMI,ZCI)
      JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,2,JF) = & 
     & MATMUL(ZMI,ZCR) + MATMUL(ZMR,ZCI)
! 2nd orientation
      ZMR = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%DATA_3D(:,:,JB,3,JF)
      ZMI = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%DATA_3D(:,:,JB,4,JF)      
      ZCR = MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,3,JF)) &
      &      + MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,4,JF))
      ZCI =-MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,3,JF)) &
      &      + MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,4,JF))
      ZCR=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%DATA_3D(:,JX,JY,2,JF)*ZCR
      ZCI=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%DATA_3D(:,JX,JY,2,JF)*ZCI
      JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,3,JF) = &
     & MATMUL(ZMR,ZCR) - MATMUL(ZMI,ZCI)
      JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%DATA_3D(:,JX,JY,4,JF) = &
     & MATMUL(ZMI,ZCR) + MATMUL(ZMR,ZCI)
    ENDDO
  ENDDO
ENDDO
DEALLOCATE(ZCR,ZCI,ZMR,ZMI)

! Temperature and surf. pressure are treated together

ALLOCATE(ZCR(NFLEVG+1),ZCI(NFLEVG+1))
ALLOCATE(ZMR(NFLEVG+1,NFLEVG+1),ZMI(NFLEVG+1,NFLEVG+1))
DO JY=1,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY
  DO JX=1,JB_STRUCT%LAMWAVELET_INFO%NWAVLATS
! need to get right vertical matrix!
    JB=JB_STRUCT%LAMWAVELET_INFO%NBLOCKXY(JX,JY)
! temperature & surf. pressure - 1st orientation
    ZMR = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%TMPSP(:,:,JB,1)
    ZMI = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%TMPSP(:,:,JB,2)
    ZCR = MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,1)) &
    &      + MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,2))
    ZCI =-MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,1)) &
    &      + MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,2))
    ZCR=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%TMPSP(:,JX,JY,1)*ZCR
    ZCI=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%TMPSP(:,JX,JY,1)*ZCI
    JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,1) = MATMUL(ZMR,ZCR) - MATMUL(ZMI,ZCI)
    JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,2) = MATMUL(ZMI,ZCR) + MATMUL(ZMR,ZCI)

! temperature & surf. pressure - 2nd orientation
    ZMR = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%TMPSP(:,:,JB,3)
    ZMI = JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVEC%TMPSP(:,:,JB,4)
    ZCR = MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,3)) &
    &      + MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,4))
    ZCI =-MATMUL(TRANSPOSE(ZMI),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,3)) &
    &      + MATMUL(TRANSPOSE(ZMR),JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,4))
    ZCR=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%TMPSP(:,JX,JY,2)*ZCR
    ZCI=JB_STRUCT%LAMWAVELET_VCOR%WAV_B_EIGVAL%TMPSP(:,JX,JY,2)*ZCI
    JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,3) = MATMUL(ZMR,ZCR) - MATMUL(ZMI,ZCI)
    JB_STRUCT%LAMWAVELET_GRID%WAV_CV_VER%TMPSP(:,JX,JY,4) = MATMUL(ZMI,ZCR) + MATMUL(ZMR,ZCI)
  ENDDO
ENDDO

DEALLOCATE(ZCR,ZCI,ZMR,ZMI)

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('EJBWAV_VCORI',1,ZHOOK_HANDLE)
END SUBROUTINE EJBWAV_VCORI
