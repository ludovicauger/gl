SUBROUTINE CENSCOV3AD(YDGEOMETRY,YDCV,YDSPEC,NENS)
  !
  !     Purpose:
  !     --------
  !       Apply SQRT(B) ensemble matrix to control vector, adjoint.
  !
  !
  !     Author.
  !     -------
  !       Y. Michel, June 2018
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
  TYPE(JB_CONTROL_VECTOR), INTENT(INOUT) :: YDCV
  TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
  INTEGER(KIND=JPIM),      INTENT(IN) :: NENS
  !     ------------------------------------------------------------------
  TYPE(SPECTRAL_FIELD) :: YDLOC

  INTEGER(KIND=JPIM) :: JENS,JIND1,JIND2,NFLEVGP1
  INTEGER(KIND=JPIM) :: JKGLO,ISTC,IENDC,IBL,JROF,JVAR,JLEV,IM
  INTEGER(KIND=JPIM) :: IOFF,IBLK
  INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC2(:)
  INTEGER(KIND=JPIM), ALLOCATABLE :: IGRB(:)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  REAL(KIND=JPRB), ALLOCATABLE :: ZSP2R(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP3(:,:,:,:), ZGP3_ENS(:,:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP2(:,:,:), ZGP2_ENS(:,:,:)

  CHARACTER (LEN=1024) ::  CLFILE
  !     ------------------------------------------------------------------
#include "egplocad.intfb.h"
#include "esplocad.intfb.h"
#include "einv_transad.h"
#include "edir_transad.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('CENSCOV3AD',0,ZHOOK_HANDLE)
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
  ALLOCATE(IGRB(YDCV%NS3D+YDCV%NS2D))
  DO JVAR=1,YDCV%NS3D+YDCV%NS2D
     IGRB(JVAR)=JVAR
  ENDDO
  CALL ALLOCATE_SPEC(YDLOC,NFLEVL,NFLEVG,NUMP,MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
       & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,YDCV%NS3D,YDCV%NS2D,IGRB) 
  YDLOC=0.0_JPRB
  ALLOCATE(ZSP2R(NVA2D,YDDIM%NSPEC2))
  ZSP2R=0.0_JPRB
  ALLOCATE(IVSETSC2(NVA2D))
  IVSETSC2(:)=NBSETSP
  ALLOCATE(ZGP3(NPROMA,NFLEVG,NVA3D,NGPBLKS))
  ALLOCATE(ZGP2(NPROMA,NVA2D,NGPBLKS))
  ZGP3=0.0_JPRB
  ZGP2=0.0_JPRB
  ! ------------------------------------------------------------------
  ! 4.0 DIRECT SPECTRAL TRANSFORM TO YDSPEC
  ! ------------------------------------------------------------------
  IF (NPSP==1) THEN
     DO IM=1,NSPEC2
        ZSP2R(1:NVA2D,IM)=YDSPEC%SP2D(IM,1:NVA2D)
     ENDDO
  ENDIF
  IF (LUVLOC) THEN
     YDSPEC%SP1D=0.0_JPRB
     CALL EDIR_TRANSAD(PSPVOR=YDSPEC%SP3D(:,:,1),PSPDIV=YDSPEC%SP3D(:,:,2),&
          & PSPSC3A=YDSPEC%SP3D(:,:,3:4), PSPSC2=ZSP2R,&
          & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
          & PGPUV=ZGP3(:,:,1:2,:),PGP3A=ZGP3(:,:,3:4,:),PGP2=ZGP2,&
          & PMEANU=YDSPEC%SP1D(:,1),PMEANV=YDSPEC%SP1D(:,2))
  ELSE
     CALL EDIR_TRANSAD(PSPSC3A=YDSPEC%SP3D(:,:,1:NVA3D),PSPSC2=ZSP2R,&
          & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
          & PGP3A=ZGP3,PGP2=ZGP2)
  ENDIF
  ! ------------------------------------------------------------------
  !* 3.0 apply Schur product with ens. pert.
  ! -------------------------
  ALLOCATE(ZGP3_ENS(NPROMA,NFLEVG,NENS,NGPBLKS))
  ALLOCATE(ZGP2_ENS(NPROMA,NENS,NGPBLKS))
  ZGP3_ENS=0.0_JPRB
  ZGP2_ENS=0.0_JPRB
  ! -------------------------
  DO JENS=1,NENS
     DO JVAR=1,NVA3D
        IF (LENSPERT2ONE) THEN
           ZGP3_ENS(:,:,JENS,:)=ZGP3_ENS(:,:,JENS,:)+ZGP3(:,:,JVAR,:)
        ELSE
           ZGP3_ENS(:,:,JENS,:)=ZGP3_ENS(:,:,JENS,:)+ZGP3(:,:,JVAR,:)*&
                & ENS%GP3ENS(:,:,JVAR,JENS,:)
        ENDIF
     ENDDO
  ENDDO
  DO JENS=1,NENS
     DO JVAR=1,NVA2D
        IF (LENSPERT2ONE) THEN
           ZGP2_ENS(:,JENS,:)=ZGP2_ENS(:,JENS,:)+ZGP2(:,JVAR,:)
        ELSE
           ZGP2_ENS(:,JENS,:)=ZGP2_ENS(:,JENS,:)+ZGP2(:,JVAR,:)*&
                & ENS%GP2ENS(:,JVAR,JENS,:)
        ENDIF
     ENDDO
  ENDDO
  !     ------------------------------------------------------------------
  DEALLOCATE(ZGP3)
  DEALLOCATE(ZGP2)
  ! ------------------------------------------------------------------
  !* 2.0 apply localization to spectral fields from the control variable
  ! ------------------------------------------------------------------
  DEALLOCATE(ZSP2R)
  DEALLOCATE(IVSETSC2)
  ALLOCATE(ZSP2R(1,YDDIM%NSPEC2))
  ALLOCATE(IVSETSC2(1))
  IVSETSC2(1)=NBSETSP
  ! -------------------------
  DO JENS=1,NENS
     ! -------------------------
     !* Square root of loc. (gridpoint)
     ! -------------------------
     IF (LGPLOC) CALL EGPLOCAD(YDGEOMETRY,ZGP3_ENS(:,:,JENS,:),ZGP2_ENS(:,JENS,:))
     ! -------------------------
     !* Transform to GP space
     ! -------------------------
     ZSP2R=0.0_JPRB
     CALL EINV_TRANSAD(PSPSC3A=YDLOC%SP3D(:,:,JENS:JENS),PSPSC2=ZSP2R,&
          & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,KVSETSC2=IVSETSC2,&
          & PGP3A=ZGP3_ENS(:,:,JENS:JENS,:),PGP2=ZGP2_ENS(:,JENS:JENS,:))
     IF (NPSP==1) THEN
        DO IM=1,NSPEC2
           YDLOC%SP2D(IM,JENS)=ZSP2R(1,IM)
        ENDDO
     ENDIF
     ! -------------------------
     !* Square root of loc. (spectral)
     ! -------------------------
     IF (LSPLOC) CALL ESPLOCAD(YDGEOMETRY,YDLOC%SP3D(:,:,JENS:JENS),YDLOC%SP2D(:,JENS:JENS))
  ENDDO
  ! -------------------------
  !* 1.0 CV to spectral field
  ! -------------------------
  YDCV%DATA=YDLOC
  !     ------------------------------------------------------------------
  DEALLOCATE(ZSP2R)
  DEALLOCATE(IVSETSC2)
  DEALLOCATE(ZGP3_ENS)
  DEALLOCATE(ZGP2_ENS)
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CENSCOV3AD',1,ZHOOK_HANDLE)
END SUBROUTINE CENSCOV3AD
