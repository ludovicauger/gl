SUBROUTINE JBVCOR_WAVELET (CDSELECT, KSCALE)

!**** *JBVCOR_WAVELET*    - "Wrapper" for wavelet Jb grid space computations

!     PURPOSE.
!     --------

!        Multiple-resolution grid space computations for wavelet Jb

!**   INTERFACE.
!     ----------

!        *CALL* *JBVCOR_WAVELET* (CDSELECT)

!     CDSELECT  :  String determining which subroutine to call
!     KSCALE    :  Wavelet scale (or 0 to indicate full model resolution)

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *TRANSINV_WAVELET* - inverse spherical transform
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
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG
USE YOMSP    , ONLY : SPA3, SPA2
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT
USE YOMWAVELET , ONLY : LJBWAVELET, GRID_DEFINITION

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)    :: CDSELECT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:,:), ZGT(:,:)

INTEGER(KIND=JPIM) :: JKGLO, IVOR, IDIV, IT, IQ, IO3, ISP, ICEND, IBL, IOFF, &
 & IGPTOT, IMAXFLDS, INGPBLKS  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "transinv_wavelet.h"
#include "transdir_wavelet.h"
END INTERFACE

#include "abor1.intfb.h"
#include "gp_offsets.intfb.h"
#include "jbvcorg.intfb.h"
#include "sujbwavvc.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOR_WAVELET',0,ZHOOK_HANDLE)
IF (KSCALE==0 .OR. .NOT.LJBWAVELET) THEN
  IGPTOT = NGPTOT
ELSE
  IGPTOT = GRID_DEFINITION(KSCALE)%NGPTOT
ENDIF

IMAXFLDS = NFLEVG*NVA3D+NVA2D
INGPBLKS = (IGPTOT+NPROMA-1)/NPROMA

ALLOCATE (ZGP(NPROMA,IMAXFLDS,INGPBLKS))
ALLOCATE (ZGT(NPROMA,IMAXFLDS))

CALL TRANSINV_WAVELET (KSCALE, ZGP, SPA3, SPA2)

CALL GP_OFFSETS (IVOR, IDIV, IT, IQ, IO3, ISP)

DO JKGLO=1,IGPTOT,NPROMA
  ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO

  IF (CDSELECT == 'P' .OR. CDSELECT == 'Q') THEN

!    Apply square-roots ,or inverse square-roots, of vertical covariance
!    matrices in scale-dependent grid space for wavelet Jb.

    CALL JBVCORG (CDSELECT(1:1),KSCALE,ICEND,&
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
  ELSEIF (CDSELECT == 'SUJBWAVVC') THEN
!    Calculate vertical covariance matrices

    CALL SUJBWAVVC (KSCALE,ICEND,&
     & GRID_DEFINITION(KSCALE)%GELAM(IOFF:),&
     & GRID_DEFINITION(KSCALE)%GELAT(IOFF:),&
     & ZGP(1,IVOR,IBL) ,ZGP(1,IDIV,IBL),&
     & ZGP(1,IT,IBL)   ,ZGP(1,IQ,IBL),&
     & ZGP(1,IO3,IBL),&
     & ZGP(1,ISP,IBL))  
  ELSE 
    WRITE (NULOUT,*) 'JBVCOR_WAVELET: INVALID VALUE FOR CDSELECT: ',CDSELECT
    CALL ABOR1 ('JBVCOR_WAVELET: INVALID VALUE FOR CDSELECT')
  ENDIF

ENDDO

CALL TRANSDIR_WAVELET (KSCALE, ZGP, SPA3, SPA2)

DEALLOCATE (ZGT)
DEALLOCATE (ZGP)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCOR_WAVELET',1,ZHOOK_HANDLE)
END SUBROUTINE JBVCOR_WAVELET
