SUBROUTINE JBVCOR_WAVELETIN (KSCALE,YD_PCV,PSPA3JB,PSPA2JB)

!**** *JBVCOR_WAVELETIN*    - "Wrapper" for wavelet Jb grid space computations

!     PURPOSE.
!     --------

!        Multiple-resolution grid space computations for wavelet Jb.
!        Adds to PSPA3JB and PSPA2JB the contribution from scale KSCALE.

!**   INTERFACE.
!     ----------

!        *CALL* *JBVCOR_WAVELETIN* (KSCALE,PCV,PSPA3JB,PSPA2JB)

!     KSCALE    :  Wavelet scale (or 0 to indicate full model resolution)
!     PCV       :  Input control vector
!     PSPA3JB   :  Contribution from scale KSACALE is added to PSPA3JB on return
!     PSPA2JB   :  Contribution from scale KSACALE is added to PSPA2 on return

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *TRANSDIR_WAVELET* - inverse spherical transform
!             *GP_OFFSETS*       - calculate offsets into gridpoint array
!             *JBVCORG*          - apply sqrt vertical covariance matrices
!             *SUJBWAVVC*        - calculate vertical covariance matrices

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

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVA   , ONLY : NVA3D    ,NVA2D
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG, NFLSUR, NSPEC2
USE YOMGEM   , ONLY : NGPTOT
USE YOMMP    , ONLY : NPSP
USE YOMWAVELET , ONLY :  GRID_DEFINITION
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PCV 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA3JB(NFLSUR,NSPEC2,NVA3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA2JB(NSPEC2,NVA2D) 

REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:,:), ZGT(:,:), ZSPA3JB(:,:,:), ZSPA2JB(:,:)

INTEGER(KIND=JPIM) :: JKGLO, IVOR, IDIV, IT, IQ, IO3, ISP, ICEND, IBL, IOFF, &
 & IGPTOT, IMAXFLDS, INGPBLKS, ISTART, JFLD, IEND  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gp_offsets.intfb.h"
#include "jbvcorg.intfb.h"
#include "transdir_wavelet.intfb.h"
#include "wavxform.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOR_WAVELETIN',0,ZHOOK_HANDLE)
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

  CALL JBVCORG ('Q',KSCALE,ICEND,&
   & GRID_DEFINITION(KSCALE)%GELAM(IOFF:),&
   & GRID_DEFINITION(KSCALE)%GELAT(IOFF:),&
   & ZGP(1,IVOR,IBL) ,ZGP(1,IDIV,IBL),&
   & ZGP(1,IT,IBL)   ,ZGP(1,IQ,IBL),&
   & ZGP(1,IO3,IBL),&
   & ZGP(1,ISP,IBL),&
   & ZGT(1,IVOR) ,ZGT(1,IDIV),&
   & ZGT(1,IT)   ,ZGT(1,IQ),&
   & ZGT(1,IO3),&
   & ZGT(1,ISP))  

  ZGP(1:ICEND,:,IBL) = ZGT(1:ICEND,:)
ENDDO
!$OMP END DO

DEALLOCATE (ZGT)
!$OMP END PARALLEL

!    Transform to spectral space, perform the convolution and add in to PSPA3JB and PSPA2JB

ALLOCATE (ZSPA3JB(NFLSUR,NSPEC2,NVA3D))
ALLOCATE (ZSPA2JB(NSPEC2,NVA2D))

CALL TRANSDIR_WAVELET (KSCALE, ZGP, ZSPA3JB, ZSPA2JB)
CALL WAVXFORM (KSCALE,ZSPA3JB,ZSPA2JB)

PSPA3JB(:,:,:) = PSPA3JB(:,:,:) + ZSPA3JB(:,:,:)
IF (NPSP == 1) PSPA2JB(:,:)   = PSPA2JB(:,:)   + ZSPA2JB(:,:)

DEALLOCATE (ZSPA3JB)
DEALLOCATE (ZSPA2JB)

DEALLOCATE (ZGP)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOR_WAVELETIN',1,ZHOOK_HANDLE)
END SUBROUTINE JBVCOR_WAVELETIN
