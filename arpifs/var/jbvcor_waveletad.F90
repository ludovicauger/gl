SUBROUTINE JBVCOR_WAVELETAD (CDSELECT, KSCALE)

!**** *JBVCOR_WAVELETAD* - "Wrapper" for wavelet Jb grid space computations

!     PURPOSE.
!     --------

!        Multiple-resolution grid space computations for wavelet Jb

!**   INTERFACE.
!     ----------

!        *CALL* *JBVCOR_WAVELETAD* (CDSELECT)

!     CDSELECT  :  String determining which subroutine to call
!     KSCALE    :  Wavelet scale (or 0 to indicate full model resolution)

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *TRANSINV_WAVELETAD* - inverse spherical transform ADJOINT
!             *TRANSDIR_WAVELETAD* - inverse spherical transform ADJOINT
!             *GP_OFFSETS*         - calculate offsets into gridpoint array
!             *JBVCORG*            - apply sqrt vertical covariance matrices


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        M. Fisher     *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 2001-08-23

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVA3D    ,NVA2D
USE YOMDIM   , ONLY : NPROMA, NFLEVG
USE YOMSP    , ONLY : SPA3, SPA2
USE YOMJG    , ONLY : MAPMOCV
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT
USE YOMWAVELET , ONLY : LJBWAVELET, GRID_DEFINITION

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN) :: CDSELECT
INTEGER_M,        INTENT(IN) :: KSCALE

REAL_B, ALLOCATABLE :: ZGP(:,:,:), ZGT(:,:)

INTEGER_M :: JKGLO, IVOR, IDIV, IT, IQ, IO3, ISV, ISP, ICEND, IBL, IOFF, &
           & IGPTOT

INTERFACE
#include "transinv_waveletad.h"
#include "transdir_waveletad.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (KSCALE==0 .OR. .NOT.LJBWAVELET) THEN
  IGPTOT = NGPTOT
ELSE
  IGPTOT = GRID_DEFINITION(KSCALE)%NGPTOT
ENDIF

ALLOCATE (ZGP(NPROMA,NFLEVG*SUM(NVA3D)+SUM(NVA2D), &
        &     (IGPTOT+NPROMA-1)/NPROMA))
ALLOCATE (ZGT(NPROMA,NFLEVG*SUM(NVA3D)+SUM(NVA2D)))

ZGP(:,:,:)=0.0_JPRB
CALL TRANSDIR_WAVELETAD (KSCALE, ZGP, SPA3, SPA2)

CALL GP_OFFSETS (IVOR, IDIV, IT, IQ, IO3, ISV, ISP)

IF (CDSELECT == 'P' .OR. CDSELECT == 'Q') THEN

!    Apply square-roots ,or inverse square-roots, of vertical covariance
!    matrices in scale-dependent grid space for wavelet Jb.

  DO JKGLO=1,IGPTOT,NPROMA
    ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    CALL JBVCORG (CDSELECT(1:1),KSCALE,ICEND &
               &,GRID_DEFINITION(KSCALE)%GELAM(IOFF)&
               &,GRID_DEFINITION(KSCALE)%GELAT(IOFF)&
               &,ZGP(1,IVOR,IBL) ,ZGP(1,IDIV,IBL)&
               &,ZGP(1,IT,IBL)   ,ZGP(1,IQ,IBL)&
               &,ZGP(1,IO3,IBL)  ,ZGP(1,ISV,IBL)&
               &,ZGP(1,ISP,IBL)&
               &,ZGT(1,IVOR)     ,ZGT(1,IDIV)&
               &,ZGT(1,IT)       ,ZGT(1,IQ)&
               &,ZGT(1,IO3)      ,ZGT(1,ISV)&
               &,ZGT(1,ISP))
    ZGP(1:ICEND,:,IBL) = ZGT(1:ICEND,:)
  ENDDO
ELSE
  WRITE (NULOUT,*) 'JBVCOR_WAVELETAD: INVALID VALUE FOR CDSELECT: ',CDSELECT
  CALL ABOR1 ('JBVCOR_WAVELETAD: INVALID VALUE FOR CDSELECT')
ENDIF


SPA3(:,:,:) = 0.0_JPRB
SPA2  (:,:) = 0.0_JPRB
CALL TRANSINV_WAVELETAD (KSCALE, ZGP, SPA3, SPA2)

DEALLOCATE (ZGT)
DEALLOCATE (ZGP)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JBVCOR_WAVELETAD
