SUBROUTINE SUENSMEM(YDGEOMETRY,KMEMBER,PSP3,PSP2,PU,PV)
!-----------------------------------------------------------------------
!*** *SUENSMEM* ***
!
!   Purpose.
!   --------
!      Setup of ensemble members: read and transform in spectral space
! 
!   Interface.
!   ----------
!      CALL SUENSMEM(YDGEOMETRY,KMEMBER,PSP3,PSP2,PU,PV)
! 
!   Explicit arguments : 
!   --------------------  
!      YDGEOMETRY : geometry type  
!      KMEMBER : member index       
!      PSP3 : 3D spectral fields
!      PSP2 : 2D spectral fields
!      PU : mean zonal wind (optional, for LAM)
!      PV : mean meridian wind (optional, for LAM)
!
!   Reference.
!   ----------
!
!   Author.
!   -------
!      Benjamin Ménétrier
! 
!   Modifications.
!   --------------
!      Original   15-04-17
!-----------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMLUN,   ONLY : NULOUT   
USE YOMCT0   , ONLY : LELAM
USE YOM_YGFL , ONLY : YGFL
USE YOMGFL   , ONLY : TGFL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMVAR   , ONLY : MBGVEC
USE YOMSP    , ONLY : SPA3
USE YOMPHY   , ONLY : YRPHY
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(IN) :: KMEMBER
REAL(KIND=JPRB),INTENT(INOUT) :: PSP3(:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSP2(:,:)
REAL(KIND=JPRB),INTENT(INOUT),OPTIONAL :: PU(:)
REAL(KIND=JPRB),INTENT(INOUT),OPTIONAL :: PV(:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IFILE
REAL(KIND=JPRB), ALLOCATABLE :: ZCPOR(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCSPD(:,:), ZCSVD(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCGFL(:,:,:)
LOGICAL :: LLDATA,LLDINOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(TGFL) :: YDGFL,YDGFL5
TYPE(TSURF) :: YDSURF
!-----------------------------------------------------------------------
#include "suspeca.intfb.h"
#include "sugridu.intfb.h"
#include "suinif.intfb.h"
#include "edir_trans.h"
#include "dir_trans.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUENSMEM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, NFLEVL=>YDDIMV%NFLEVL, &
 & NUMSPFLDS=>YGFL%NUMSPFLDS, NPROMA=>YDDIM%NPROMA, &
 & NBSETLEV=>YDMP%NBSETLEV, YQ=>YGFL%YQ, LREASUR=>YRPHY%LREASUR)
!-----------------------------------------------------------------------
!* Allocation
ALLOCATE(ZCPOR(NSPEC2))
ALLOCATE(ZCSPD(NFLEVL,NSPEC2))
ALLOCATE(ZCSVD(NFLEVL,NSPEC2))
ALLOCATE(ZCGFL(NFLEVL,NSPEC2,NUMSPFLDS))

!* Indices to read ensemble member KMEMBER in OPENFAINFO
IFILE=20
MBGVEC=KMEMBER

IF (LELAM) THEN
   !* Read spectral fields
   LLDINOR=.FALSE.
   CALL SUSPECA(YDGEOMETRY,YDGFL,YDGFL5,IFILE,LLDATA,PSP3(:,:,1),PSP3(:,:,2),PSP3(:,:,3), &
      & ZCGFL,PSP2(:,1),ZCPOR,ZCSPD,ZCSVD,PU,PV,LDINOR=LLDINOR)
   IF (LLDATA) WRITE(NULOUT,*) 'SUSPECA  LLDATA TRUE'

   !* Read grid-point fields
   IF ( YGFL%NUMGPFLDS>0 ) THEN
     CALL SUGRIDU(YDGEOMETRY,YDGFL,IFILE)
   ENDIF

   !* Transform humidity in spectral space
   IF (YQ%LSP) THEN
     PSP3(:,:,4)=ZCGFL(:,:,YQ%MPSP)
   ENDIF
   IF (YQ%LGP) THEN
    CALL DIR_TRANS(PSPSCALAR=PSP3(:,:,4),KPROMA=NPROMA,KVSETSC=NBSETLEV,PGP=YDGFL%GFL(:,:,YQ%MP,:))
   ENDIF
ELSE
   !* Read spectral fields
   LREASUR=.FALSE.
   CALL SUINIF(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,IFILE,SPA3)
   PSP3(:,:,1:4) = SPA3%SP3D(:,:,1:4)
   PSP2(:,1) = SPA3%SP2D(:,1)
ENDIF

!* TODO: LSPRT to add ?

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUENSMEM',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE SUENSMEM
