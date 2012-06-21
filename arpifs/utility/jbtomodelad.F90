SUBROUTINE JBTOMODELAD

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NS3D     ,NS2D   ,NS1D   ,NPROMA
USE YOMSP    , ONLY : SPA3,   SPA2,   SPA1
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YQ       ,YO3
USE YOMSPJB  , ONLY : SPA3JB, SPA2JB, SPA1JB, SPQJB, SPO3JB
USE YOMCVA    ,ONLY : NVA3D,  NVA2D,  NVA1D
USE YOMMP    , ONLY : NBSETLEV

#ifdef DOC

!**** *JBTOMODELAD * - Routine to transfer control variable spectral fields to model state fields  - adjoint

!     Purpose.
!     --------
!           Transfer from SPA3, SPA2, SPA1 and possibly GFL to SPA3JB, SPA2JB and SPA1JB

!**   Interface.
!     ----------
!        *CALL* *JBTOMODELJB*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 2004-10-26
!        C. Fischer 21-May-2005  Aladin spectral transforms added

#endif

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "einv_transad.h"
#include "inv_transad.h"
END INTERFACE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('JBTOMODELAD',0,ZHOOK_HANDLE)

! Transfer 3D Spectral JB fields to model state fields. There might be more spectral JB fields 
! than model state spectral fields. In that case an invers transform is required to get
! grid point model state fields.

IF (NS3D > NVA3D) THEN
  CALL ABOR1('JPTOMODELAD: UNEXPECTED INCONSITENCY NS3D > NVA3D ')
ENDIF

! Plain copy where both model state and Jb are spectral fields
SPA3JB(:,:,1:NS3D)=SPA3(:,:,1:NS3D)

! Transform  grid point model state fields to spectral Jb fields, where required
IF (NS3D < NVA3D) THEN
  IF (YQ%LGP) THEN
    IF (YQ%LGPJB) THEN
      CALL ABOR1('JPTOMODEL: GRID POINT JB FOR Q NOT AVAILABLE ')
    ELSE
      IF (.NOT.LELAM) THEN
        CALL INV_TRANSAD(PGP=GFL(:,:,YQ%MP,:),KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PSPSCALAR=SPQJB)
      ELSE
        CALL EINV_TRANSAD(PGP=GFL(:,:,YQ%MP,:),KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PSPSCALAR=SPQJB)
      ENDIF
    ENDIF
  ENDIF
  IF (YO3%LGP) THEN
    IF (YO3%LGPJB) THEN
      CALL ABOR1('JPTOMODEL: GRID POINT JB FOR OZONE NOT AVAILABLE ')
    ELSE
      IF (.NOT.LELAM) THEN
        CALL INV_TRANSAD(PGP=GFL(:,:,YO3%MP,:),KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PSPSCALAR=SPO3JB)
      ELSE
        CALL EINV_TRANSAD(PGP=GFL(:,:,YO3%MP,:),KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PSPSCALAR=SPO3JB)
      ENDIF
    ENDIF
  ENDIF
ENDIF

! For spectral 2D fields there will most likely be more spectral model state fields than
!  JB fields. That is OK.

IF (NS2D <  NVA2D) THEN
  CALL ABOR1('JPTOMODELAD: PROBLEMS WITH DIMENSIONING OF SPA2 AND SPA2JB. NS2D < NVA2D ')
ENDIF


SPA2JB(:,1:NVA2D)=SPA2(:,1:NVA2D)

IF (NS1D == NVA1D) THEN
  SPA1JB(:,:)=SPA1(:,:)
ELSEIF (NVA1D == 0) THEN
  ! do nothing - no spa1jb segment allocated
ELSE
  CALL ABOR1('JPTOMODEL: PROBLEMS WITH DIMENSIONING OF SPA1 AND SPA1JB. NS1D /= NVA1D AND NVA1D /= 0')
ENDIF

IF (LHOOK) CALL DR_HOOK('JBTOMODELAD',1,ZHOOK_HANDLE)

END SUBROUTINE JBTOMODELAD
