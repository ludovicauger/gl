SUBROUTINE JBTOMODEL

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

!**** *JBTOMODEL * - Routine to transfer control variable spectral fields to model state fields

!     Purpose.
!     --------
!           Transfer for SPA3JB, SPA2JB and SPA1JB to SPA3, SPA2, SPA1 and possibly GFL

!**   Interface.
!     ----------
!        *CALL* *JBTOMODEL*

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
#include "einv_trans.h"
#include "inv_trans.h"
END INTERFACE


#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('JBTOMODEL',0,ZHOOK_HANDLE)

! Transfer 3D Spectral JB fields to model state fields. There might be more spectral JB fields 
! than model state spectral fields. In that case an inverse transform is required to get
! grid point model state fields.


IF (NS3D > NVA3D) THEN
  CALL ABOR1('JPTOMODEL: UNEXPECTED INCONSITENCY NS3D > NVA3D ')
ENDIF

! Plain copy of spectral model state variables
SPA3(:,:,1:NS3D)=SPA3JB(:,:,1:NS3D)

! Transform spectral Jb fields to grid point model state fields where required
IF (NS3D < NVA3D) THEN
  IF (YQ%LGP) THEN
    IF (YQ%LGPJB) THEN
      CALL ABOR1('JPTOMODEL: GRID POINT JB FOR Q NOT AVAILABLE ')
    ELSE
      IF (.NOT.LELAM) THEN
        CALL INV_TRANS(PSPSCALAR=SPQJB,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YQ%MP,:))
      ELSE
        CALL EINV_TRANS(PSPSCALAR=SPQJB,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YQ%MP,:))
      ENDIF
    ENDIF
  ENDIF
  IF (YO3%LGP) THEN
    IF (YO3%LGPJB) THEN
      CALL ABOR1('JPTOMODEL: GRID POINT JB FOR OZONE NOT AVAILABLE ')
    ELSE
      IF (.NOT.LELAM) THEN
        CALL INV_TRANS(PSPSCALAR=SPO3JB,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YO3%MP,:))
      ELSE
        CALL EINV_TRANS(PSPSCALAR=SPO3JB,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
         & PGP=GFL(:,:,YO3%MP,:))
      ENDIF
    ENDIF
  ENDIF
ENDIF

! For spectral 2D fields there will most likely be more spectral model state fields than
!  JB fields. That is OK.

IF (NS2D <  NVA2D) THEN
  CALL ABOR1('JPTOMODEL: PROBLEMS WITH DIMENSIONING OF SPA2 AND SPA2JB. NS2D < NVA2D ')
ENDIF

SPA2(:,1:NVA2D)=SPA2JB(:,1:NVA2D)

IF (NS1D == NVA1D) THEN
  SPA1(:,:)=SPA1JB(:,:)
ELSEIF (NVA1D == 0) THEN
  SPA1(:,:)=0.0_JPRB
ELSE
  CALL ABOR1('JPTOMODEL: PROBLEMS WITH DIMENSIONING OF SPA1 AND SPA1JB. NS1D /= NVA1D AND NVA1D /= 0')
ENDIF

IF (LHOOK) CALL DR_HOOK('JBTOMODEL',1,ZHOOK_HANDLE)

END SUBROUTINE JBTOMODEL
