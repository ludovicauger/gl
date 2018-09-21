SUBROUTINE CENSCOV3(YDGEOMETRY,YDCV,YDSPEC,NENS)
  !
  !     Purpose:
  !     --------
  !       Apply SQRT(B) ensemble matrix to control vector.
  !
  !
  !     Author.
  !     -------
  !         Y. Michel, June 2018
  !
  !     Modifications.
  !     --------------
  !     ------------------------------------------------------------------
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMJG    , ONLY : JB_STRUCT
  USE YOMCT0   , ONLY : LELAM
  USE YOMLUN   , ONLY : NULOUT
  USE YOMCVA   , ONLY : CVA_DATA
  USE JB_CONTROL_VECTORS_BASE_MOD
  USE SPECTRAL_FIELDS_MOD
  USE YOMENSCOV, ONLY : ENS,LSPLOC,LGPLOC,LENSPERT2ONE,LUVLOC
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !* arguments
  TYPE(GEOMETRY),          INTENT(IN)    :: YDGEOMETRY
  TYPE(JB_CONTROL_VECTOR), INTENT(IN)    :: YDCV
  TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
  INTEGER(KIND=JPIM),      INTENT(IN) :: NENS
  !     ------------------------------------------------------------------
  TYPE(SPECTRAL_FIELD) :: YDLOC

  INTEGER(KIND=JPIM) :: JENS,JIND1,JIND2
  INTEGER(KIND=JPIM) :: JKGLO,ISTC,IENDC,IBL,JROF,JVAR,JLEV,IM
  INTEGER(KIND=JPIM) :: IOFF,IBLK,JS3D,JS2D
  INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)
  INTEGER(KIND=JPIM), ALLOCATABLE :: IGRB(:)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  REAL(KIND=JPRB), ALLOCATABLE :: ZSP2R(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:,:), ZGP3_ENS(:,:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP2(:,:,:), ZGP2_ENS(:,:,:)

  CHARACTER (LEN=1024) ::  CLFILE
  !     ------------------------------------------------------------------
#include "egploc.intfb.h"
#include "esploc.intfb.h"
#include "einv_trans.h"
#include "edir_trans.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('CENSCOV3',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,&
       & YDGEM=>YDGEOMETRY%YRGEM,YDMP=>YDGEOMETRY%YRMP,YDLAP=>YDGEOMETRY%YRLAP)
  ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL,NFLEVG=>YDDIMV%NFLEVG,&
       & NPROMA=>YDDIM%NPROMA,NGPTOT=>YDGEM%NGPTOT,&
       & NBSETLEV=>YDMP%NBSETLEV,NBSETSP=>YDMP%NBSETSP,&
       & NVA3D=>CVA_DATA%NVA3D,NVA2D=>CVA_DATA%NVA2D,&
       & NPSP=>YDMP%NPSP,NSPEC2=>YDDIM%NSPEC2,NGPBLKS=>YDDIM%NGPBLKS,&
       & NSMAX=>YDDIM%NSMAX,NMSMAX=>YDDIM%NMSMAX,&
       & MYMS=>YDLAP%MYMS,MYLEVS=>YDMP%MYLEVS,NUMP=>YDDIM%NUMP,&
       & NALLMS=>YDMP%NALLMS,NPSURF=>YDMP%NPSURF,&
       & NPTRLL=>YDMP%NPTRLL,NPTRMS=>YDMP%NPTRMS,NUMLL=>YDMP%NUMLL)
    !     ------------------------------------------------------------------
    ! 0.0 ALLOCATIONS
    ! ------------------------------------------------------------------
  IF (YDCV%NS3D.NE.NENS .OR. YDCV%NS2D.NE.NENS) CALL ABOR1("DIMENSIONS")
  ALLOCATE(IGRB(YDCV%NS3D+YDCV%NS2D))
  DO JVAR=1,YDCV%NS3D+YDCV%NS2D
     IGRB(JVAR)=JVAR
  ENDDO
  CALL ALLOCATE_SPEC(YDLOC,NFLEVL,NFLEVG,NUMP,MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
       & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,YDCV%NS3D,YDCV%NS2D,IGRB) 
  ! -------------------------
  !* 1.0 CV to spectral field
  ! -------------------------
  YDLOC=YDCV%DATA
  ! ------------------------------------------------------------------
  !* 2.0 apply localization to spectral fields from the control variable
  ! ------------------------------------------------------------------
  ALLOCATE(ZSP2R(1,YDDIM%NSPEC2))
  ALLOCATE(IVSETSC2(1))
  IVSETSC2(1)=NBSETSP
  ALLOCATE(ZGP3_ENS(NPROMA,NFLEVG,NENS,NGPBLKS))
  ALLOCATE(ZGP2_ENS(NPROMA,NENS,NGPBLKS))
  ZGP3_ENS=0.0_JPRB
  ZGP2_ENS=0.0_JPRB
  ! -------------------------
  DO JENS=1,NENS
     ! -------------------------
     !* Square root of loc. (spectral)
     ! -------------------------
     IF (LSPLOC) CALL ESPLOC(YDGEOMETRY,YDLOC%SP3D(:,:,JENS:JENS),YDLOC%SP2D(:,JENS:JENS))
     ! -------------------------
     !* Transform to GP space
     ! -------------------------
     ZSP2R=0.0_JPRB
     IF (NPSP==1) THEN
        DO IM=1,NSPEC2
           ZSP2R(1,IM)=YDLOC%SP2D(IM,JENS)
        ENDDO
     ENDIF
     CALL EINV_TRANS(PSPSC3A=YDLOC%SP3D(:,:,JENS:JENS),PSPSC2=ZSP2R,&
          & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
          & PGP3A=ZGP3_ENS(:,:,JENS:JENS,:),PGP2=ZGP2_ENS(:,JENS:JENS,:))
     ! -------------------------
     !* Square root of loc. (gridpoint)
     ! -------------------------
     IF (LGPLOC) CALL EGPLOC(YDGEOMETRY,ZGP3_ENS(:,:,JENS,:),ZGP2_ENS(:,JENS,:))
  ENDDO
  CALL DEALLOCATE_SPEC(YDLOC)
  ! -------------------------
  !* 3.0 apply Schur product with ens. pert.
  ! -------------------------
  ALLOCATE(ZGP3(NPROMA,NFLEVG,NVA3D,NGPBLKS))
  ALLOCATE(ZGP2(NPROMA,NVA2D,NGPBLKS))
  ZGP3=0.0_JPRB
  ZGP2=0.0_JPRB
  ! -------------------------
  DO JVAR=1,NVA3D
     DO JENS=1,NENS
        IF (LENSPERT2ONE) THEN
           ZGP3(:,:,JVAR,:)=ZGP3(:,:,JVAR,:)+ZGP3_ENS(:,:,JENS,:)
        ELSE
           ZGP3(:,:,JVAR,:)=ZGP3(:,:,JVAR,:)+ZGP3_ENS(:,:,JENS,:)* &
                & ENS%GP3ENS(:,:,JVAR,JENS,:)
        ENDIF
     ENDDO
  ENDDO
  DO JVAR=1,NVA2D
     DO JENS=1,NENS
        IF (LENSPERT2ONE) THEN
           ZGP2(:,JVAR,:)=ZGP2(:,JVAR,:)+ZGP2_ENS(:,JENS,:)
        ELSE
           ZGP2(:,JVAR,:)=ZGP2(:,JVAR,:)+ZGP2_ENS(:,JENS,:)*&
                & ENS%GP2ENS(:,JVAR,JENS,:)
        ENDIF
     ENDDO
  ENDDO
  !     ------------------------------------------------------------------
  DEALLOCATE(ZGP3_ENS)
  DEALLOCATE(ZGP2_ENS)
  ! ------------------------------------------------------------------
  ! 4.0 DIRECT SPECTRAL TRANSFORM TO YDSPEC
  ! ------------------------------------------------------------------
  DEALLOCATE(ZSP2R)
  DEALLOCATE(IVSETSC2)
  YDSPEC=0.0_JPRB
  ALLOCATE(ZSP2R(NVA2D,YDDIM%NSPEC2))
  ZSP2R=0.0_JPRB
  ALLOCATE(IVSETSC2(NVA2D))
  IVSETSC2(:)=NBSETSP
  IF (LUVLOC) THEN
     CALL EDIR_TRANS(PSPVOR=YDSPEC%SP3D(:,:,1),PSPDIV=YDSPEC%SP3D(:,:,2),&
          & PSPSC3A=YDSPEC%SP3D(:,:,3:4), PSPSC2=ZSP2R,&
          & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
          & PGPUV=ZGP3(:,:,1:2,:),PGP3A=ZGP3(:,:,3:4,:),PGP2=ZGP2,&
          & PMEANU=YDSPEC%SP1D(:,1),PMEANV=YDSPEC%SP1D(:,2))
     YDSPEC%SP1D=0.0_JPRB
  ELSE
     CALL EDIR_TRANS(PSPSC3A=YDSPEC%SP3D(:,:,1:NVA3D),PSPSC2=ZSP2R,&
          & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
          & PGP3A=ZGP3,PGP2=ZGP2)
  ENDIF
  IF (NPSP==1) THEN
     DO IM=1,NSPEC2
        YDSPEC%SP2D(IM,1:NVA2D)=ZSP2R(1:NVA2D,IM)
     ENDDO
  ENDIF
  !     ------------------------------------------------------------------
  DEALLOCATE(ZSP2R)
  DEALLOCATE(IVSETSC2)
  DEALLOCATE(ZGP3)
  DEALLOCATE(ZGP2)
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CENSCOV3',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE CENSCOV3
