SUBROUTINE COBSALLAD(YDGEOMETRY,YDMTRAJ,YDGMV,YDSURF,YDGOM,YDECVAR,PGFL,PGMV,PGMVS,PSD_VD,LDAFTER_GP_MODEL)

!**** *COBSALLAD* 

!     Purpose. 
!     --------

!        Interpolation to Observation points (adjoint). Called twice, both before
!        and after the GP model, so as to allow the use of diagnostic 
!        fields in observation operators. 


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
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    -------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MTRAJ_MOD  , ONLY : MTRAJ
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV     , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LOBS, LELAM
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMVRTL  , ONLY : LIDMODEL
USE YOM_YGFL , ONLY : YGFL
USE EINT_MOD , ONLY : YROA
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_MAKE_PRE_INTERP, GOM_FINISH_PRE_INTERP,&
 & TYPE_PRE_INTERP_ACCESS, GOM_PRE_INTERP_ACCESS, GOM_SENDOBS_NUMBER_AD
USE YOMECTAB , ONLY : TECVAR
USE TESTVAR_MIX,ONLY: LTESTADJM

!    -------------------------------------------------------------------

IMPLICIT NONE

!    -------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(INOUT) :: YDECVAR
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)  , INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VDD%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
LOGICAL           ,INTENT(IN)    :: LDAFTER_GP_MODEL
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
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
  & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM0=>YGFL%NDIM0, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & GFL_DEPART=>YDGFL5%GFL_DEPART, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & GMVS_DEPART=>YDGMV5%GMVS_DEPART, GMV_DEPART=>YDGMV5%GMV_DEPART, &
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

IF (LDAFTER_GP_MODEL) THEN

  CALL GOM_MAKE_PRE_INTERP(YROA%NASLB1,YDGOM)
  CALL GOM_PRE_INTERP_ACCESS(YDGOM,YLPRE)

  DO JTSLOT = YDECVAR%NTSLOTNOS,YDECVAR%NTSLOTNOE,-1
    YDECVAR%NTSLOTNO  = JTSLOT
    CALL OBSHORAD(YDGEOMETRY,YROA,GOM_SENDOBS_NUMBER_AD(YDGOM,JTSLOT),YDGOM,JTSLOT)
  ENDDO

  CALL SLEXTPOLAD(YDDIM,YROA,YLPRE%ILEN_STORAGE,YLPRE%RPAROB1,YLPRE%STORAGE)

  IF (LTESTADJM) THEN
    YLPRE%STORAGE(:,:) = 0.0_JPRB
  ENDIF

ENDIF

CALL GSTATS(35,0)

IF (LOBS) THEN

  CALL GSTATS(1043,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL COBSAD(YDGEOMETRY,YDGMV,YDSURF,1,ICEND,YROA,JKGLO,YRGSGEOM(IBL),&
      & PGMV(:,:,:,IBL),PGMVS(:,:,IBL),PGFL(:,:,:,IBL),PSD_VD(:,:,IBL),&
      & YDGOM,LDAFTER_GP_MODEL)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1043,1)

  IF(.NOT. LDAFTER_GP_MODEL) CALL GOM_FINISH_PRE_INTERP(YDGOM)

ENDIF

IF (LIDMODEL .AND. (.NOT. LDAFTER_GP_MODEL)) THEN
      GMV_DEPART(:,:,1:YT0%NDIM,:) =GMV_DEPART(:,:,1:YT0%NDIM,:)+&
   & PGMV(:,:,1:YT0%NDIM,:)
      GMVS_DEPART(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)+&
   & PGMVS(:,1:YT0%NDIMS,:)
      GFL_DEPART(:,:,1:NDIM0,:) = GFL_DEPART(:,:,1:NDIM0,:)+&
   & PGFL(:,:,1:NDIM0,:)
ENDIF

CALL GSTATS(35,1)

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COBSALLAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSALLAD
