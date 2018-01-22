SUBROUTINE COBSALLTL(YDGEOMETRY,YGFL,YDPHY,YDROB,YDGMV,YDSURF,YDGOM,YDGOM5,YDECVAR,PGFL,PGMV,PGMVS,PSD_VD, &
 & PSD_VN,LDGP_DONE,LDUPD_DONE)

!**** *COBSALLTL* 

!     Purpose. 
!     --------

!        Interpolation to Observation points (TL). 

!     Interface.
!     ----------
!        *CALL* *COBSALLTL(....)

!        Explicit arguments :
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        John Hague

!     Modifications.
!     --------------
!        J.Hague Mar 2011: Central part of SCAN2MTL for Observation Interpolation
!        J.Hague Mar-2011: YDGOM Derived type added
!        J.Hague Jun-2011: Calls to COSBSALL moved to SCAN2MTL, Only YGOM filled
!        J.Hague Aug-2011: RPAROB1 part of YDGOM
!        A.Geer  Dec-2011: Called both before and after physics, for diagnostic fields
!        J Hague May-2012: Updated for new_gom
!        G. Mozdzynski (May 2012): further cleaning
!        A.Geer  Nov-2012  GOMS more private: new access methods
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        A.Geer  Aug-2013  Called only once now, after GP_MODEL
!        R. El Khatib 27-Jul-2016 interface to eslextpol
!        Ph. Lopez    24-May-2017 Moved accumulated precipitation from model to GOM.
!    -------------------------------------------------------------------

USE YOMPHY             , ONLY : TPHY
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LOBS, LELAM
USE YOMMP0             , ONLY : NPROC, LSLDEBUG
USE YOMVRTL            , ONLY : LOBSTL, LIDMODEL
USE YOM_YGFL           , ONLY : TYPE_GFLD
USE EINT_MOD           , ONLY : SL_STRUCT
USE GOM_MOD            , ONLY : TYPE_GOM, GOM_MAKE_PRE_INTERP, GOM_FINISH_PRE_INTERP,&
 &                              TYPE_PRE_INTERP_ACCESS, GOM_PRE_INTERP_ACCESS, GOM_SENDOBS_NUMBER,&
 &                              GOM_ROTATE_UV
USE YOMECTAB           , ONLY : TECVAR

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TPHY)        ,INTENT(INOUT) :: YDPHY
TYPE(TYPE_GFLD)   ,INTENT(INOUT) :: YGFL
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDROB
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(TSURF)       ,INTENT(INOUT) :: YDSURF
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM
TYPE(TYPE_GOM)    ,INTENT(IN)    :: YDGOM5 ! Trajectory gom is curently only needed to supply compass for rotate_uv
TYPE(TECVAR)      ,INTENT(IN)    :: YDECVAR
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VD(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VDD%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
!LLL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VN(YDGEOMETRY%YRDIM%NPROMA,YDSURF%YSD_VND%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)
!LLL
LOGICAL           ,INTENT(IN)    :: LDGP_DONE ! To handle the last timestep, when GP model
                                             ! does not run
LOGICAL          , INTENT(IN)    :: LDUPD_DONE ! Used by neutral winds (affects scatterometer only)

!    -------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IBL, ICEND,  IOFF, JKGLO, IGPCOMP, JTSLOT
INTEGER(KIND=JPIM) :: IDUMARR(2)
TYPE(TYPE_PRE_INTERP_ACCESS) :: YLPRE
LOGICAL :: LLINC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "obshor.intfb.h"
#include "cobs.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"
#include "check_sl_struct.intfb.h"

IF (LHOOK) CALL DR_HOOK('COBSALLTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM0=>YGFL%NDIM0, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YSD_VDD=>YDSURF%YSD_VDD)
! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF
LLINC=.FALSE.

IF (LIDMODEL) THEN
  CALL ABOR1(' LIDMODEL not supported')
! PGMV(:,:,1:YT0%NDIM,:) = GMV_DEPART(:,:,1:YT0%NDIM,:)
! PGMVS(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)
! PGFL(:,:,1:NDIM0,:) = GFL_DEPART(:,:,1:NDIM0,:)
ENDIF

IF (LOBS) THEN
  CALL GOM_MAKE_PRE_INTERP(YDROB%NASLB1,YDGOM)

  CALL GSTATS(1041,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    IF(LOBSTL)THEN
      CALL COBS(YDGEOMETRY,YDGMV,YDSURF,YGFL,YDPHY,1,ICEND,NDIMGMV,YDROB,JKGLO,IBL,&
        & PGMV(:,:,:,IBL),PGMVS(:,:,IBL),PGFL(:,:,:,IBL),&
        & YDGOM,LDGP_DONE,LDUPD_DONE,&
!LLL        & PSD_VD=PSD_VD(:,:,IBL))
        & PSD_VD=PSD_VD(:,:,IBL),PSD_VN=PSD_VN(:,:,IBL))
    ELSE
      CALL ABOR1(' LOBSTL=false should not occur in COBSALLTL')
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1041,1)
ENDIF

IF (LOBS) THEN

  CALL GOM_PRE_INTERP_ACCESS(YDGOM,YLPRE)

  ! Distributed memory : communication between processors
  IF (NPROC > 1) THEN
    CALL GSTATS(59,0)
    CALL SLCOMM(YDROB,IDUMARR,YLPRE%ILEN_STORAGE,LLINC,0,YLPRE%STORAGE)
    CALL GSTATS(59,1)
  ENDIF

  IF (.NOT.LELAM) THEN
    CALL SLEXTPOL(YDDIM,YDROB,YLPRE%ILEN_STORAGE,IDUMARR,1,YLPRE%RPAROB1,YLPRE%STORAGE)
    IF( LSLDEBUG) CALL CHECK_SL_STRUCT(YDROB,'SLEXTPOL')
  ELSE
    CALL ESLEXTPOL(YDGEOMETRY,YDROB,YLPRE%ILEN_STORAGE,IDUMARR,1,YLPRE%STORAGE)
    IF (LSLDEBUG) THEN
      CALL ABOR1('COBSALLTL: call to CHECK_SL_STRUCT not ready for plane geometry')
    ENDIF
  ENDIF

  IF(LOBSTL)THEN
    DO JTSLOT = YDECVAR%NTSLOTNOS,YDECVAR%NTSLOTNOE
!YT      MTSLOTNO  = JTSLOT

      ! Interpolation by timeslot
      CALL OBSHOR(YDGEOMETRY,YDROB,.FALSE.,GOM_SENDOBS_NUMBER(YDGOM,JTSLOT),YDGOM,JTSLOT)

      ! Wind rotation for non-cartesian and rotated grids
      IF( YDGEM%NSTTYP > 1 .OR. LELAM ) THEN
        CALL GOM_ROTATE_UV(JTSLOT,YDGOM,YDGOM5)
      ENDIF

    ENDDO
  ELSE
    CALL ABOR1(' LOBSTL=false should not occur in COBSALLTL')
  ENDIF

  CALL GOM_FINISH_PRE_INTERP(YDGOM)

ENDIF

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COBSALLTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSALLTL
