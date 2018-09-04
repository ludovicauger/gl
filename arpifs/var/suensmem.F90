SUBROUTINE SUENSMEM(YDGEOMETRY,YDMODEL,YDSP,KMEMBER,PSP3,PSP2,PU,PV)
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
USE TYPE_MODEL  , ONLY : MODEL
USE YOEPHLI     , ONLY : TEPHLI
USE YOMDYN      , ONLY : TDYN
USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
USE YOMLUN      , ONLY : NULOUT   
USE YOMCT0      , ONLY : LELAM
USE YOMGFL      , ONLY : TGFL
USE GEOMETRY_MOD, ONLY : GEOMETRY
USE SPECTRAL_FIELDS_MOD
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE YOMVAR   , ONLY : MBGVEC
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KMEMBER
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PSP3(:,:,:)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PSP2(:,:)
REAL(KIND=JPRB)     ,INTENT(INOUT), OPTIONAL :: PU(:)
REAL(KIND=JPRB)     ,INTENT(INOUT), OPTIONAL :: PV(:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IFILE
LOGICAL :: LLDATA,LLDINOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE (SPECTRAL_FIELD) :: YLSP
TYPE(TGFL) :: YDGFL,YDGFL5
TYPE(TSURF) :: YDSURF
TYPE(TCFU) :: YDCFU
TYPE(TXFU) :: YDXFU
!-----------------------------------------------------------------------
#include "suspeca.intfb.h"
#include "sugridu.intfb.h"
#include "suinif.intfb.h"
#include "edir_trans.h"
#include "dir_trans.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUENSMEM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV,YDMP=>YDGEOMETRY%YRMP, &
 & YDML_GCONF=>YDMODEL%YRML_GCONF, YDDYN=>YDMODEL%YRML_DYN%YRDYN, &
 & YDEPHLI=>YDMODEL%YRML_PHY_SLIN%YREPHLI, YGFL=>YDMODEL%YRML_GCONF%YGFL)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, NFLEVL=>YDDIMV%NFLEVL, &
 & NUMSPFLDS=>YGFL%NUMSPFLDS, NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL,&
 & NBSETLEV=>YDMP%NBSETLEV, YQ=>YGFL%YQ)
!-----------------------------------------------------------------------
!* Allocation

CALL ALLOCATE_SPEC (YLSP, YDSP)

!* Indices to read ensemble member KMEMBER in OPENFAINFO
IFILE=20
MBGVEC=KMEMBER

IF (LELAM) THEN
   !* Read spectral fields
   LLDINOR=.FALSE.
   CALL SUSPECA(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDMODEL%YRML_LBC,YLSP,IFILE,LLDATA,LDINOR=LLDINOR)

   PSP3(:,:,1) = YLSP%VOR
   PSP3(:,:,2) = YLSP%DIV
   PSP3(:,:,3) = YLSP%T
   PSP2(:,1)   = YLSP%SP
   PU          = YLSP%UB
   PV          = YLSP%VB

   IF (LLDATA) WRITE(NULOUT,*) 'SUSPECA  LLDATA TRUE'

   !* Read grid-point fields
   IF ( YGFL%NUMGPFLDS>0 ) THEN
     CALL SUGRIDU(YDGEOMETRY,YDEPHLI,YDML_GCONF,YDMODEL%YRML_LBC,YDSP,YDGFL,IFILE)
   ENDIF

   !* Transform humidity in spectral space
   IF (YQ%LSP) THEN
     PSP3(:,:,4)=YLSP%GFL(:,:,YQ%MPSP)
   ENDIF
   IF (YQ%LGP) THEN
     CALL EDIR_TRANS(PSPSCALAR=PSP3(:,:,4),KPROMA=NPROMA,KRESOL=NRESOL,KVSETSC=NBSETLEV,PGP=YDGFL%GFL(:,:,YQ%MP,:))
   ENDIF
ELSE
   !* Read spectral fields
   CALL SUINIF(YDGEOMETRY,YDGFL,YDSURF,YLSP,YDCFU,YDXFU,YDMODEL,IFILE)
   PSP3(:,:,1) = YLSP%VOR
   PSP3(:,:,2) = YLSP%DIV
   PSP3(:,:,3) = YLSP%T
   PSP3(:,:,4) = YLSP%Q
   PSP2(:,1)   = YLSP%SP
ENDIF

!* TODO: LSPRT to add ?

!-----------------------------------------------------------------------

CALL DEALLOCATE_SPEC (YLSP)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUENSMEM',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE SUENSMEM

