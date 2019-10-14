SUBROUTINE COBSALLAD(YDGEOMETRY,YGFL,YDROA,YDGMV,YDSURF,YDGOM,YDGOM5,YDECVAR,PGFL,PGMV,PGMVS,PSD_VD,PSD_VN)

!**** *COBSALLAD* 

!     Purpose. 
!     --------

!        Interpolation to Observation points (adjoint). 

!     Interface.
!     ----------
!        *CALL* *COBSALLAD(....)

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        John Hague   

!     Modifications.
!     --------------
!        J.Hague Mar 2011: COBSALLAD replaces part of SCAN2MAD
!        J.Hague Mar-2011: YDGOM Derived type added
!        J.Hague Aug-2011: RPAROB1 part of YDGOM
!        A.Geer  Dec-2011: Called both before and after physics, for diagnostic fields
!        J.Hague/A.Geer 28-May-2012 GOM rewrite
!        G. Mozdzynski (May 2012): further cleaning
!        A.Geer  Nov-2012  GOMS more private: new access methods
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!        A.Geer  Aug-2013  Called only once now, after physics
!        Ph. Lopez May-2017 Moved accumulated precipitation from model to GOM.
!    -------------------------------------------------------------------


USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LOBS, LELAM
USE YOMVRTL            , ONLY : LIDMODEL
USE YOM_YGFL           , ONLY : TYPE_GFLD
USE EINT_MOD           , ONLY : SL_STRUCT
USE GOM_MOD            , ONLY : TYPE_GOM, GOM_MAKE_PRE_INTERP, GOM_FINISH_PRE_INTERP,&
 &                              TYPE_PRE_INTERP_ACCESS, GOM_PRE_INTERP_ACCESS, GOM_SENDOBS_NUMBER_AD, &
 &                              GOM_ROTATE_UV_AD
USE YOMECTAB           , ONLY : TECVAR
USE TESTVAR_MIX        , ONLY: LTESTADJM

!    -------------------------------------------------------------------

IMPLICIT NONE

!    -------------------------------------------------------------------

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TYPE_GFLD)   ,INTENT(INOUT) :: YGFL
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDROA
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(TSURF)       ,INTENT(INOUT) :: YDSURF
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM
TYPE(TYPE_GOM)    ,INTENT(IN)    :: YDGOM5 ! Trajectory gom is curently only needed to supply compass for rotate_uv
TYPE(TECVAR)      ,INTENT(IN)    :: YDECVAR
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VDD%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
!LLL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VN(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VND%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
!LLL

INTEGER(KIND=JPIM) :: IBL, ICEND, IOFF,JKGLO,IGPCOMP, JTSLOT
TYPE(TYPE_PRE_INTERP_ACCESS) :: YLPRE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "cobsad.intfb.h"
#include "obshorad.intfb.h"
#include "slextpolad.intfb.h"
#include "abor1.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSALLAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM0=>YGFL%NDIM0, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YSD_VDD=>YDSURF%YSD_VDD)
!    -------------------------------------------------------------------

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

IF (.NOT.LOBS) CALL ABOR1('COBSALLAD: not LOBS')

CALL GOM_MAKE_PRE_INTERP(YDROA%NASLB1,YDGOM)
CALL GOM_PRE_INTERP_ACCESS(YDGOM,YLPRE)

DO JTSLOT = YDECVAR%NTSLOTNOE,YDECVAR%NTSLOTNOS,-1
!YT  MTSLOTNO  = JTSLOT

  ! Wind rotation for non-cartesian and rotated grids
  IF( YDGEM%NSTTYP > 1 .OR. LELAM ) THEN
    CALL GOM_ROTATE_UV_AD(JTSLOT,YDGOM,YDGOM5)
  ENDIF

  CALL OBSHORAD(YDGEOMETRY,YDROA,GOM_SENDOBS_NUMBER_AD(YDGOM,JTSLOT),YDGOM,JTSLOT)
ENDDO

CALL SLEXTPOLAD(YDDIM,YDROA,YLPRE%ILEN_STORAGE,YLPRE%RPAROB1,YLPRE%STORAGE)

IF (LTESTADJM) THEN
  YLPRE%STORAGE(:,:) = 0.0_JPRB
ENDIF

CALL GSTATS(35,0)

IF (LOBS) THEN

  CALL GSTATS(1043,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL COBSAD(YDGEOMETRY,YDGMV,YDSURF,YGFL,1,ICEND,YDROA,JKGLO,IBL,&
!LLL      & PGMV(:,:,:,IBL),PGMVS(:,:,IBL),PGFL(:,:,:,IBL),PSD_VD(:,:,IBL),&
      & PGMV(:,:,:,IBL),PGMVS(:,:,IBL),PGFL(:,:,:,IBL),PSD_VD(:,:,IBL),PSD_VN(:,:,IBL),&
      & YDGOM)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1043,1)

  CALL GOM_FINISH_PRE_INTERP(YDGOM)

ENDIF

IF (LIDMODEL) THEN
  CALL ABOR1(' LIDMODEL not supported')
!     GMV_DEPART(:,:,1:YT0%NDIM,:) =GMV_DEPART(:,:,1:YT0%NDIM,:)+&
!  & PGMV(:,:,1:YT0%NDIM,:)
!     GMVS_DEPART(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)+&
!  & PGMVS(:,1:YT0%NDIMS,:)
!     GFL_DEPART(:,:,1:NDIM0,:) = GFL_DEPART(:,:,1:NDIM0,:)+&
!  & PGFL(:,:,1:NDIM0,:)
ENDIF

CALL GSTATS(35,1)

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COBSALLAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSALLAD
