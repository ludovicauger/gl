SUBROUTINE JBVCOR_WAVELETAD (KSCALE,YD_PCV,PSPA3,PSPA2)

!**** *JBVCOR_WAVELETAD*    - "Wrapper" for wavelet Jb grid space computations

!     PURPOSE.
!     --------

!        Multiple-resolution grid space computations for wavelet Jb.
!        Adds to PSPA3 and PSPA2 the contribution from scale KSCALE.

!**   INTERFACE.
!     ----------

!        *CALL* *JBVCOR_WAVELET* (KSCALE,PCV,PSPA2,PSPA2)

!     KSCALE    :  Wavelet scale (or 0 to indicate full model resolution)
!     PCV       :  Input control vector
!     PSPA3     :  Contribution from scale KSACALE is added to PSPA3 on return
!     PSPA2     :  Contribution from scale KSACALE is added to PSPA2 on return

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *TRANSDIR_WAVELET* - inverse spherical transform
!             *GP_OFFSETS*       - calculate offsets into gridpoint array
!             *JBVCORG*          - apply sqrt vertical covariance matrices

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        M. Fisher     *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 2001-08-23
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Fisher      17-Mar-2004 Control vector in grid space(s)

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA   , ONLY : NVA3D    ,NVA2D, YSCALP
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG, NFLSUR, NSPEC2
USE YOMGEM   , ONLY : NGPTOT
USE YOMMP    , ONLY : NPSP
USE YOMWAVELET , ONLY :  GRID_DEFINITION
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PCV 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA3(NFLSUR,NSPEC2,NVA3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA2(NSPEC2,NVA2D) 
REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:,:), ZGT(:,:), ZSPA3(:,:,:), ZSPA2(:,:)

INTEGER(KIND=JPIM) :: JKGLO, IVOR, IDIV, IT, IQ, IO3, ISP, ICEND, IBL, IOFF, &
 & IGPTOT, IMAXFLDS, INGPBLKS, ISTART, JFLD, IEND  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gp_offsets.intfb.h"
#include "jbvcorg.intfb.h"
#include "transinv_waveletad.intfb.h"
#include "wavxform.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOR_WAVELETAD',0,ZHOOK_HANDLE)
IGPTOT = GRID_DEFINITION(KSCALE)%NGPTOT

IMAXFLDS = NFLEVG*NVA3D+NVA2D
INGPBLKS = (IGPTOT+NPROMA-1)/NPROMA

ALLOCATE (ZGP(NPROMA,IMAXFLDS,INGPBLKS))

DO JFLD=1,IMAXFLDS
  DO JKGLO=1,IGPTOT,NPROMA
    ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    ISTART = YD_PCV%ibgn_scale(KSCALE) + (JFLD-1)*NPROMA + (IBL-1)*NPROMA*IMAXFLDS
    IEND  =ISTART-1+ICEND

    ZGP(1:ICEND,JFLD,IBL) = YD_PCV%initcv(ISTART:IEND)
  ENDDO
ENDDO

CALL GP_OFFSETS (IVOR, IDIV, IT, IQ, IO3, ISP)

!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,IOFF,ZGT)
ALLOCATE (ZGT(NPROMA,IMAXFLDS))

!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,IGPTOT,NPROMA
  ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO

!    Apply square-roots of vertical covariance
!    matrices in scale-dependent grid space for wavelet Jb.

  CALL JBVCORG ('P',KSCALE,ICEND,&
   & GRID_DEFINITION(KSCALE)%GELAM(IOFF:),&
   & GRID_DEFINITION(KSCALE)%GELAT(IOFF:),&
   & ZGP(1,IVOR,IBL) ,ZGP(1,IDIV,IBL),&
   & ZGP(1,IT,IBL)   ,ZGP(1,IQ,IBL),&
   & ZGP(1,IO3,IBL),&
   & ZGP(1,ISP,IBL),&
   & ZGT(1,IVOR)     ,ZGT(1,IDIV),&
   & ZGT(1,IT)       ,ZGT(1,IQ),&
   & ZGT(1,IO3),&
   & ZGT(1,ISP))  

  ZGP(1:ICEND,:,IBL) = ZGT(1:ICEND,:)
ENDDO
!$OMP END DO

DEALLOCATE (ZGT)
!$OMP END PARALLEL

!    Convert from Euclidean inner product to area-weighted inner product

DO JFLD=1,IMAXFLDS
  DO JKGLO=1,IGPTOT,NPROMA
    ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    ISTART = YD_PCV%ibgn_scale(KSCALE) + (JFLD-1)*NPROMA + (IBL-1)*NPROMA*IMAXFLDS
    IEND  =ISTART-1+ICEND

    ZGP(1:ICEND,JFLD,IBL) = ZGP(1:ICEND,JFLD,IBL)*YSCALP%initcv(ISTART:IEND)
  ENDDO
ENDDO

!    Transform to spectral space, perform the convolution and add in to PSPA3 and PSPA2

ALLOCATE (ZSPA3(NFLSUR,NSPEC2,NVA3D))
ALLOCATE (ZSPA2(NSPEC2,NVA2D))

ZSPA3(:,:,:) = 0.0_JPRB
ZSPA2(:,:)   = 0.0_JPRB
CALL TRANSINV_WAVELETAD (KSCALE, ZGP, ZSPA3, ZSPA2)
CALL WAVXFORM (KSCALE,ZSPA3,ZSPA2)

PSPA3(:,:,:) = PSPA3(:,:,:) + ZSPA3(:,:,:)
IF (NPSP == 1) PSPA2(:,1:NVA2D)   = PSPA2(:,1:NVA2D)   + ZSPA2(:,1:NVA2D)

DEALLOCATE (ZSPA3)
DEALLOCATE (ZSPA2)

DEALLOCATE (ZGP)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOR_WAVELETAD',1,ZHOOK_HANDLE)
END SUBROUTINE JBVCOR_WAVELETAD
