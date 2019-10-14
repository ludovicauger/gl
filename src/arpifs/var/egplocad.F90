SUBROUTINE EGPLOCAD(YDGEOMETRY,ZGP3,ZGP2)
  !
  !**** *EGPLOCAD*
  !****
  !
  !     Purpose:
  !     --------
  !       Apply square-root of localization, LAM.
  !       *** ADJOINT ***
  !
  !**   Interface.
  !     ----------
  !     CALL EGPLOCAD
  !
  !     Method.
  !     -------
  !
  !     Externals.
  !     ----------   
  !
  !     Author.
  !     -------
  !     Y. Michel, Jan 2017.
  !
  !     Modifications.
  !     --------------
  !      Y. Michel, April 2018 : blocking removal
  !     ------------------------------------------------------------------
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YOMENSCOV , ONLY : GP_LOC,LAPPLY_LOC_VERT,LAPPLY_LOC_HORZ
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !* arguments
  TYPE(GEOMETRY),          INTENT(IN) :: YDGEOMETRY
  REAL(KIND=JPRB),  INTENT(INOUT) :: ZGP3(:,:,:)
  REAL(KIND=JPRB),  INTENT(INOUT) :: ZGP2(:,:)
  !     ------------------------------------------------------------------
  REAL(KIND=JPRB), ALLOCATABLE :: Z1D(:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGP(:,:)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  INTEGER(KIND=JPIM) :: JBL,JLEV,JPASS,NFLEVGP1
  INTEGER(KIND=JPIM) :: JKGLO,JROF,IBL,ISTC,IENDC
  !     ------------------------------------------------------------------
#include "eapply_pll_rf3d.intfb.h"
#include "apply_rf1dad.intfb.h"
#include "interp_cubic1dad.intfb.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EGPLOCAD',0,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
  ASSOCIATE(NGPTOT=>YDGEM%NGPTOT,NPROMA=>YDDIM%NPROMA,&
       & NFLEVG=>YDDIMV%NFLEVG,NGPBLKS=>YDDIM%NGPBLKS)
    !  ------------------------------------------------------------------
  NFLEVGP1=NFLEVG+1
  IF (SIZE(ZGP3,1) /= NPROMA) CALL ABOR1("BAD ARRAY SIZE")
  IF (SIZE(ZGP2,1) /= NPROMA) CALL ABOR1("BAD ARRAY SIZE")
  IF (SIZE(ZGP3,3) /= NGPBLKS) CALL ABOR1("BAD ARRAY SIZE")
  IF (SIZE(ZGP2,2) /= NGPBLKS) CALL ABOR1("BAD ARRAY SIZE")
  IF (SIZE(GP_LOC%DEFV,1) /= NFLEVGP1) CALL ABOR1("BAD ARRAY SIZE")
  ALLOCATE(Z1D(NFLEVGP1))
  ALLOCATE(ZGP(NGPTOT,NFLEVGP1))
  !     ------------------------------------------------------------------
  !* unblocking
  !     ------------------------------------------------------------------
  DO JLEV=1,NFLEVG
     DO JKGLO=1,NGPTOT,NPROMA
        ISTC=1
        IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        DO JROF=ISTC,IENDC
           ZGP(JKGLO-1+JROF,JLEV)=ZGP3(JROF,JLEV,IBL)
        ENDDO
     ENDDO
  ENDDO
  DO JKGLO=1,NGPTOT,NPROMA
     ISTC=1
     IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
     IBL=(JKGLO-1)/NPROMA+1
     DO JROF=ISTC,IENDC
        ZGP(JKGLO-1+JROF,NFLEVGP1)=ZGP2(JROF,IBL)
     ENDDO
  ENDDO
  !     ------------------------------------------------------------------
  !* normalization
  !     ------------------------------------------------------------------
  DO JLEV=1,NFLEVGP1
     ZGP(:,JLEV)=GP_LOC%NORM(JLEV)*ZGP(:,JLEV)
  ENDDO
  !     ------------------------------------------------------------------
  !* vertical
  !     ------------------------------------------------------------------
  IF (LAPPLY_LOC_VERT) THEN
     DO JBL=1,NGPTOT
        CALL INTERP_CUBIC1DAD(GP_LOC%DEFV,ZGP(JBL,:),Z1D)
        ZGP(JBL,:)=Z1D(:)
        DO JPASS=1,GP_LOC%NPASSESV
           CALL APPLY_RF1DAD(ZGP(JBL,:),Z1D,GP_LOC%ALPHAV,GP_LOC%MATGV)
           ZGP(JBL,:)=Z1D(:)
        ENDDO
     ENDDO
  ENDIF
  !     ------------------------------------------------------------------
  !* horizontal
  !     ------------------------------------------------------------------
  IF (LAPPLY_LOC_HORZ) THEN
     CALL EAPPLY_PLL_RF3D(YDGEOMETRY,ZGP,GP_LOC%ALPHAH,GP_LOC%MATGH,GP_LOC%NORDERH,GP_LOC%NPASSESH)
  ENDIF
  !     ------------------------------------------------------------------
  !* blocking
  !     ------------------------------------------------------------------
  DO JLEV=1,NFLEVG
     DO JKGLO=1,NGPTOT,NPROMA
        ISTC=1
        IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        DO JROF=ISTC,IENDC
           ZGP3(JROF,JLEV,IBL)=ZGP(JKGLO-1+JROF,JLEV)
        ENDDO
     ENDDO
  ENDDO
  DO JKGLO=1,NGPTOT,NPROMA
     ISTC=1
     IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
     IBL=(JKGLO-1)/NPROMA+1
     DO JROF=ISTC,IENDC
        ZGP2(JROF,IBL)=ZGP(JKGLO-1+JROF,NFLEVGP1)
     ENDDO
  ENDDO
  !     ------------------------------------------------------------------
  DEALLOCATE(Z1D)
  DEALLOCATE(ZGP)
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EGPLOCAD',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE EGPLOCAD
