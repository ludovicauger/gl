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
<<<<<<< HEAD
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
=======
USE TYPE_MODEL  , ONLY : MODEL
USE YOEPHLI     , ONLY : TEPHLI
USE YOMDYN      , ONLY : TDYN
USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
USE YOMLUN      , ONLY : NULOUT   
USE YOMCT0      , ONLY : LELAM
USE YOMGFL      , ONLY : TGFL
>>>>>>> mf-CY46T1_bf.02
USE GEOMETRY_MOD, ONLY : GEOMETRY
USE SPECTRAL_FIELDS_MOD
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE YOMVAR   , ONLY : MBGVEC
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
<<<<<<< HEAD
TYPE(GEOMETRY),INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(IN) :: KMEMBER
REAL(KIND=JPRB),INTENT(INOUT) :: PSP3(:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSP2(:,:)
REAL(KIND=JPRB),INTENT(INOUT),OPTIONAL :: PU(:)
REAL(KIND=JPRB),INTENT(INOUT),OPTIONAL :: PV(:)
=======
TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KMEMBER
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PSP3(:,:,:)
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PSP2(:,:)
REAL(KIND=JPRB)     ,INTENT(INOUT), OPTIONAL :: PU(:)
REAL(KIND=JPRB)     ,INTENT(INOUT), OPTIONAL :: PV(:)
>>>>>>> mf-CY46T1_bf.02
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IFILE
LOGICAL :: LLDATA,LLDINOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE (SPECTRAL_FIELD) :: YLSP
TYPE(TGFL) :: YDGFL,YDGFL5
TYPE(TSURF) :: YDSURF
<<<<<<< HEAD
=======
TYPE(TCFU) :: YDCFU
TYPE(TXFU) :: YDXFU
>>>>>>> mf-CY46T1_bf.02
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
<<<<<<< HEAD
 & NUMSPFLDS=>YGFL%NUMSPFLDS, NPROMA=>YDDIM%NPROMA, &
 & NBSETLEV=>YDMP%NBSETLEV, YQ=>YGFL%YQ, LREASUR=>YRPHY%LREASUR)
=======
 & NUMSPFLDS=>YGFL%NUMSPFLDS, NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL,&
 & NBSETLEV=>YDMP%NBSETLEV, YQ=>YGFL%YQ)
>>>>>>> mf-CY46T1_bf.02
!-----------------------------------------------------------------------
!* Allocation

<<<<<<< HEAD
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

=======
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

>>>>>>> mf-CY46T1_bf.02
!-----------------------------------------------------------------------

CALL DEALLOCATE_SPEC (YLSP)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUENSMEM',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE SUENSMEM

