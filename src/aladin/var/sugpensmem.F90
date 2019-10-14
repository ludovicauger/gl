SUBROUTINE SUGPENSMEM(YDGEOMETRY,YDMODEL,YDSP,KMEMBER,PGP3,PGP2)
!-----------------------------------------------------------------------
!*** *SUGPENSMEM* ***
!
!   Purpose.
!   --------
!      Setup of ensemble members: read and transform in gp space
! 
!   Interface.
!   ----------
!      CALL SUGPENSMEM(YDGEOMETRY,KMEMBER,PGP3,PGP2)
! 
!   Explicit arguments : 
!   --------------------  
!      YDGEOMETRY : geometry type  
!      KMEMBER : member index
!  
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
USE YOMCVA   , ONLY : CVA_DATA
USE YOMENSCOV, ONLY : LUVLOC
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KMEMBER
REAL(KIND=JPRB),INTENT(INOUT) :: PGP3(:,:,:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PGP2(:,:,:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IFILE, IM
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)
LOGICAL :: LLDATA,LLDINOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZSP3(:,:,:), ZSP2(:,:), ZSP2R(:,:)
REAL(KIND=JPRB) :: ZU(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZV(YDGEOMETRY%YRDIMV%NFLEVG)
TYPE (SPECTRAL_FIELD) :: YLSP
TYPE(TGFL) :: YDGFL,YDGFL5
TYPE(TSURF) :: YDSURF
TYPE(TCFU) :: YDCFU
TYPE(TXFU) :: YDXFU
!-----------------------------------------------------------------------
#include "suspeca.intfb.h"
#include "sugridu.intfb.h"
#include "suinif.intfb.h"
#include "einv_trans.h"
#include "inv_trans.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGPENSMEM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV,YDMP=>YDGEOMETRY%YRMP, &
 & YDML_GCONF=>YDMODEL%YRML_GCONF, YDDYN=>YDMODEL%YRML_DYN%YRDYN, &
 & YDEPHLI=>YDMODEL%YRML_PHY_SLIN%YREPHLI, YGFL=>YDMODEL%YRML_GCONF%YGFL)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, NFLEVL=>YDDIMV%NFLEVL, &
 & NUMSPFLDS=>YGFL%NUMSPFLDS, NPROMA=>YDDIM%NPROMA, &
 & NBSETLEV=>YDMP%NBSETLEV, NBSETSP=>YDMP%NBSETSP, NPSP=>YDMP%NPSP,&
 & YQ=>YGFL%YQ,&
 & NVA3D=>CVA_DATA%NVA3D,NVA2D=>CVA_DATA%NVA2D)
!-----------------------------------------------------------------------
!* Allocation
CALL ALLOCATE_SPEC(YLSP, YDSP)
ALLOCATE(ZSP3(NFLEVL,NSPEC2,NVA3D))
ALLOCATE(ZSP2(NSPEC2,NVA2D))
ALLOCATE(ZSP2R(NVA2D,NSPEC2))
ALLOCATE(IVSETSC2(NVA2D))
IVSETSC2(:)=NBSETSP

!* Indices to read ensemble member KMEMBER in OPENFAINFO
IFILE=20
MBGVEC=KMEMBER

IF (LELAM) THEN
   !* Read spectral fields
   LLDINOR=.FALSE.
   CALL SUSPECA(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDMODEL%YRML_LBC,YLSP,IFILE,LLDATA,LDINOR=LLDINOR)
   ZSP3(:,:,1) = YLSP%VOR
   ZSP3(:,:,2) = YLSP%DIV
   ZSP3(:,:,3) = YLSP%T
   ZSP2(:,1)   = YLSP%SP
   ZU          = YLSP%UB
   ZV          = YLSP%VB

   IF (LLDATA) WRITE(NULOUT,*) 'SUSPECA  LLDATA TRUE'

   !* Read grid-point fields
   IF ( YGFL%NUMGPFLDS>0 ) THEN
     CALL SUGRIDU(YDGEOMETRY,YDEPHLI,YDML_GCONF,YDMODEL%YRML_LBC,YDSP,YDGFL,IFILE)
  ENDIF
  
   IF (LUVLOC) THEN
      !* Transform to gp space and convert to reduced wind
      !* should we put rather indices such as IPT ?
      CALL EINV_TRANS(PSPVOR=ZSP3(:,:,1),PSPDIV=ZSP3(:,:,2),&
           & PSPSC3A=ZSP3(:,:,3:3),PSPSC2=ZSP2R,&
           & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
           & PGPUV=PGP3(:,:,1:2,:),PGP3A=PGP3(:,:,3:3,:),PGP2=PGP2,&
           & PMEANU=ZU,PMEANV=ZV)
   ELSE
      !* Transform to gp space
      CALL EINV_TRANS(PSPSC3A=ZSP3(:,:,1:3),PSPSC2=ZSP2R,&
           & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
           & PGP3A=PGP3(:,:,1:3,:),&
           & PGP2=PGP2(:,1:NVA2D,:))
   ENDIF
   IF (YQ%LGP) THEN
      PGP3(:,:,4,:)=YDGFL%GFL(:,:,YQ%MP,:)
   ENDIF
ELSE
   !* Read spectral fields
   CALL SUINIF(YDGEOMETRY,YDGFL,YDSURF,YLSP,YDCFU,YDXFU,YDMODEL,IFILE)
   ZSP3(:,:,1) = YLSP%VOR
   ZSP3(:,:,2) = YLSP%DIV
   ZSP3(:,:,3) = YLSP%T
   ZSP3(:,:,4) = YLSP%Q
   ZSP2(:,1)   = YLSP%SP
   !* Untested *!
   DO IM=1,NSPEC2
      IF(NPSP==1) ZSP2R(:,IM)=ZSP2(IM,:)
   ENDDO
   CALL INV_TRANS(PSPSC3A=ZSP3(:,:,1:NVA3D),PSPSC2=ZSP2R,&
        & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2, &
        & PGP3A=PGP3(:,:,1:NVA3D,:),&
        & PGP2=PGP2(:,1:NVA2D,:))
ENDIF

!* TODO: LSPRT to add ?

!-----------------------------------------------------------------------
!* Deallocation
DEALLOCATE(ZSP3)
DEALLOCATE(ZSP2)
DEALLOCATE(ZSP2R)
CALL DEALLOCATE_SPEC (YLSP)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGPENSMEM',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE SUGPENSMEM

