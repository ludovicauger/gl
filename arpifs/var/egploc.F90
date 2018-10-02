SUBROUTINE EGPLOC(YDGEOMETRY,ZGP3,ZGP2)
  !
  !**** *EGPLOC*
  !****
  !
  !     Purpose:
  !     --------
  !       Apply square-root of localization, LAM.
  !
  !**   Interface.
  !     ----------
  !     CALL EGPLOC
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
  USE YOMENSCOV, ONLY : GP_LOC,LAPPLY_LOC_VERT,LAPPLY_LOC_HORZ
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
#include "apply_rf1d.intfb.h"
#include "interp_cubic1d.intfb.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EGPLOC',0,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
  ASSOCIATE(NGPTOT=>YDGEM%NGPTOT,NPROMA=>YDDIM%NPROMA,&
       & NFLEVG=>YDDIMV%NFLEVG,NGPBLKS=>YDDIM%NGPBLKS)
    !     ------------------------------------------------------------------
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
  !* horizontal
  !     ------------------------------------------------------------------
  IF (LAPPLY_LOC_HORZ) THEN
     CALL EAPPLY_PLL_RF3D(YDGEOMETRY,ZGP,GP_LOC%ALPHAH,GP_LOC%MATGH,GP_LOC%NORDERH,GP_LOC%NPASSESH)
  ENDIF
  !     ------------------------------------------------------------------
  !* vertical
  !     ------------------------------------------------------------------
  IF (LAPPLY_LOC_VERT) THEN
     DO JBL=1,NGPTOT
        DO JPASS=1,GP_LOC%NPASSESV
           CALL APPLY_RF1D(ZGP(JBL,:),Z1D,GP_LOC%ALPHAV,GP_LOC%MATGV)
           ZGP(JBL,:)=Z1D(:)
        ENDDO
        CALL INTERP_CUBIC1D(GP_LOC%DEFV,Z1D,ZGP(JBL,:))
     ENDDO
  ENDIF
  !     ------------------------------------------------------------------
  !* normalization
  !     ------------------------------------------------------------------
  DO JLEV=1,NFLEVGP1
     ZGP(:,JLEV)=GP_LOC%NORM(JLEV)*ZGP(:,JLEV)
  ENDDO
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
IF (LHOOK) CALL DR_HOOK('EGPLOC',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE EGPLOC
