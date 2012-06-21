SUBROUTINE GPTOSPNORM

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NS3D     ,NS2D   ,NPROMA,  NFLSUR,  NSPEC2
USE YOMSP    , ONLY : SPA3,   SPA2
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YQ       ,YO3
USE YOMSPJB  , ONLY : SPA3JB, SPA2JB, SPQJB, SPO3JB
USE YOMCVA    ,ONLY : NVA3D,  NVA2D
USE YOMMP    , ONLY : NBSETLEV
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *GPTOSPNORM * - Routine to transfer control variable spectral fields to model state fields  - adjoint

!     Purpose.
!     --------
!           Transfer from SPA3, SPA2, and possibly GFL to SPA3JB, SPA2JB and SPA1JB

!**   Interface.
!     ----------
!        *CALL* *GPTOSPNORM*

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

#endif

IMPLICIT NONE

LOGICAL         :: LLNEWALLOC3D, LLNEWALLOC2D
REAL(KIND=JPRB) :: ZSPA3JB(NFLSUR,NSPEC2,NVA3D)
REAL(KIND=JPRB) :: ZSPA2JB(NSPEC2,NVA2D)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "dir_trans.h"
END INTERFACE

#include "spnorm.intfb.h"
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('GPTOSPNORM',0,ZHOOK_HANDLE)

! Transfer 3D Spectral JB fields to model state fields. There might be more spectral JB fields 
! than model state spectral fields. In that case an invers transform is required to get
! grid point model state fields.

IF (NS3D > NVA3D) THEN
  CALL ABOR1('GPTOSPNORM: UNEXPECTED INCONSITENCY NS3D > NVA3D ')
ENDIF

! If allocated, save SPA3JB and SPA2JB in temporary arrays

IF (ALLOCATED(SPA3JB)) THEN
  LLNEWALLOC3D=.FALSE.
ELSE
  ALLOCATE(SPA3JB(NFLSUR,NSPEC2,NVA3D))
  LLNEWALLOC3D=.TRUE.
ENDIF
ZSPA3JB(:,:,:)=SPA3JB(:,:,:)

IF (ALLOCATED(SPA2JB)) THEN
  LLNEWALLOC2D=.FALSE.
ELSE
  ALLOCATE(SPA2JB(NSPEC2,NVA2D))
  LLNEWALLOC2D=.TRUE.
ENDIF
ZSPA2JB(:,:)=SPA2JB(:,:)

! Plain copy where both model state and Jb are spectral fields
SPA3JB(:,:,1:NS3D)=SPA3(:,:,1:NS3D)

! Transform  grid point model state fields to spectral Jb fields, where required
IF (NS3D < NVA3D) THEN
  IF (YQ%LGP) THEN
    IF (YQ%LGPJB) THEN
      CALL ABOR1('JPTOMODEL: GRID POINT JB FOR Q NOT AVAILABLE ')
    ELSE
      CALL DIR_TRANS(PGP=GFL(:,:,YQ%MP,:),KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PSPSCALAR=SPQJB)
    ENDIF
  ENDIF
  IF (YO3%LGP) THEN
    IF (YO3%LGPJB) THEN
      CALL ABOR1('GPTOSPNORM: GRID POINT JB FOR OZONE NOT AVAILABLE ')
    ELSE
      CALL DIR_TRANS(PGP=GFL(:,:,YO3%MP,:),KVSETSC=NBSETLEV,KPROMA=NPROMA,&
       & PSPSCALAR=SPO3JB)
    ENDIF
  ENDIF
ENDIF

! For spectral 2D fields there will most likely be more spectral model state fields than
!  JB fields. That is OK.

IF (NS2D <  NVA2D) THEN
  CALL ABOR1('GPTOSPNORM: PROBLEMS WITH DIMENSIONING OF SPA2 AND SPA2JB. NS2D < NVA2D ')
ENDIF

SPA2JB(:,1:NVA2D)=SPA2(:,1:NVA2D)

! Spectral norm of Jb variables
WRITE(NULOUT,*) 'GPTOSPNORM: Spectral Norms of spectral and transformed gp fields' 
CALL SPNORM(1)

! Deallocate SPA3JB/SPA2JB or restore the original content
IF (LLNEWALLOC3D) THEN
  DEALLOCATE(SPA3JB)
ELSE
  SPA3JB(:,:,:)=ZSPA3JB(:,:,:)
ENDIF
IF (LLNEWALLOC2D) THEN
  DEALLOCATE(SPA2JB)
ELSE
  SPA2JB(:,:)=ZSPA2JB(:,:)
ENDIF


IF (LHOOK) CALL DR_HOOK('GPTOSPNORM',1,ZHOOK_HANDLE)

END SUBROUTINE GPTOSPNORM
