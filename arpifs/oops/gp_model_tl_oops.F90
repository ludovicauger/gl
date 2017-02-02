#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE GP_MODEL_TL_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDCONF,LD_DFISTEP,PTRAJEC_oops)

! GP_MODEL_TL - Model (Tangent Linear), OOPS version

! Purpose
! -------
!   Interface to Tangent linear grid-point model

! Interface
! ---------
!   CDCONF - configuration of work (see doc.)

! Externals
! ---------
!   See the "include" topic below.

! Method
! ------

! Reference
! ---------
!   ECMWF Research Department documentation of the IFS

! Author
! ------
!   Deborah Salmond (ECMWF)

! Modifications
! -------------
!   06-Mar-2001 C. Fischer  Merge LAM version into global code
!      Mar-2002 J. Vivoda   PC schemes for NH dynamics (LPC_XXXX keys)
!   01-Oct-2003 M. Hamrud   CY28 Cleaning
!   10-Jun-2004 J. Masek    NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad   Make clearer the tests for PC scheme.
!      Jul-2004 K. Yessad   Modularization of CPGTL according to CPG.
!     C. Fischer   01-03-06: Merge LAM version into global code
!     J.Vivoda (03-2002) PC schemes for NH dynamics (LPC_XXXX keys) 
!     M.Hamrud     01-Oct-2003 CY28 Cleaning
!   03-03-2006  R.Brozkova set T1 arrays to zero for security (extension zone problem)
!   05-04-2002  M. Jidane  : CY31 Phasing
!   01-08-2006  D. Salmond : 4D-Var rain assimilation
!   04-Jun-2007 M. Jidane  : Fix NSLCORE bug
!   25-Apr-2008 A. Geer    : Multiple sensor 4D-Var rain assimilation
!   23-Sep-2008 A. Geer    : Allow ADTEST to work with 4D-Var rain assimilation
!   09-Mar-2009 W. Bell    : Add azimuth angle for windsat-like sensors
!   16-Dec-2009 F. Karbou  : Allow surface emissivity estimation
!   04-Dec-2009 H. Hersbach: Tag for surface field update
!   21-Sep-2010 A. Geer    : Streamline the all-sky code
!   G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   J.Hague      (Sep 2011): L_OK now set in SCAN2M
!   11-Jan-2012 A. Geer    : Remove rain assimilation (MWAVE) - it's in HOP now
!   19-Mar_2012 F. Vana    : bug fix for LSPRT
!   13-Jun-2012 A. Geer    : Trajectory ambiguity means some GFL5 are filled by callpartl
!   10-Aug-2012 P. Lopez   : Added rain gauge assimilation
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   F. Vana  28-Nov-2013   : Redesigned trajectory handling
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPIM, JPRB
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK
USE YOEPHY        , ONLY : YREPHY
USE YOMCT0        , ONLY : LR2D, LSLAG, LELAM
USE YOMLCZ        , ONLY : GPFORCEU ,GPFORCEV ,GPFORCET ,GPFORCEQ   
USE YOMVRTL       , ONLY : LOBSTL
USE YOM_YGFL      , ONLY : YGFL
USE YOPHNC        , ONLY : YRPHNC
USE YOMGBRAD      , ONLY : LEGBRAD_ACTIVE
USE YOMRAINGG     , ONLY : LERAINGG_ACTIVE, NACCLX
USE YOMCT3        , ONLY : NSTEP
USE YOMPHY2       , ONLY : YRPHY2
USE YOMDYNA       , ONLY : LGRADSP
USE EINT_MOD      , ONLY : YRSL
USE PTRSLB1       , ONLY : YRPTRSLB1
USE PTRSLB2       , ONLY : YRPTRSLB2
USE PTRSLB15      , ONLY : YRPTRSLB15
USE YOMTRAJ_OOPS  , ONLY : TRAJ_TYPE_oops

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)         ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)          ,INTENT(INOUT) :: YDMTRAJ
CHARACTER(LEN=9)     ,INTENT(IN)    :: CDCONF
LOGICAL              ,INTENT(IN)    :: LD_DFISTEP
TYPE(TRAJ_TYPE_oops) ,INTENT(INOUT) :: PTRAJEC_oops
!    -------------------------------------------------------------------
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF1AUX(:,:), ZSLBUF1(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF15AUX(:,:), ZSLBUF15(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF2(:,:,:)

INTEGER(KIND=JPIM) :: IBL, ICEND, IGPCOMP, JKGLO, JROF, JFLD, JBL, J

REAL(KIND=JPRB) :: ZZZ

! Arrays for radar assimilation
REAL(KIND=JPRB), ALLOCATABLE :: ZGBRAD_OBS_BUF(:), ZGBRAD_RR_BUF_TL(:)
INTEGER(KIND=JPIM), ALLOCATABLE:: IGBRAD_BUF(:)

! Arrays for rain gauge assimilation
REAL(KIND=JPRB), ALLOCATABLE :: ZRAINGG_OBS_BUF(:,:), ZRAINGG_RR_BUF_TL(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE:: IRAINGG_BUF(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "call_sl_tl.intfb.h"
#include "cpg2lagtl.intfb.h"
#include "cpg2tl.intfb.h"
#include "cpglagtl.intfb.h"
#include "cpg_drv_tl_oops.intfb.h"
#include "ec_phys_drv_tl.intfb.h"
#include "gbrad_get_tl.intfb.h"
#include "gbrad_put_tl.intfb.h"
#include "raingg_get_tl.intfb.h"
#include "raingg_put_tl.intfb.h"

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_MODEL_TL_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV,  &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM,  &
 & YDMP=>YDGEOMETRY%YRMP, YDCSGEOM=>YDGEOMETRY%YRCSGEOM,YDGSGEOM=>YDGEOMETRY%YRGSGEOM,YDVAB=>YDGEOMETRY%YRVAB,  &
 & YDVETA=>YDGEOMETRY%YRVETA, &
 & YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA, YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDVSPLIP=>YDGEOMETRY%YRVSPLIP, &
 & YDVSLETA=>YDGEOMETRY%YRVSLETA, YDHSLMER=>YDGEOMETRY%YRHSLMER, YDSPGEOM=>YDGEOMETRY%YSPGEOM)

ASSOCIATE(NDIM0=>YGFL%NDIM0, NDIM1=>YGFL%NDIM1, NDIM5=>YGFL%NDIM5, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LEGBRAD=>YREPHY%LEGBRAD, LEPHYS=>YREPHY%LEPHYS, LERAINGG=>YREPHY%LERAINGG, &
 & NPRACCL=>YREPHY%NPRACCL, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, &
 & GFL=>YDGFL%GFL, &
 & GFL5=>YDGFL5%GFL5, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, YT0=>YDGMV%YT0, YT1=>YDGMV%YT1, &
 & YT9=>YDGMV%YT9, &
 & GMV5=>YDGMV5%GMV5, GMV5S=>YDGMV5%GMV5S, YT5=>YDGMV5%YT5, &
 & LETRAJP=>YRPHNC%LETRAJP, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & NFLDSLB15=>YRPTRSLB15%NFLDSLB15, &
 & NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & SD_VD=>YDSURF%SD_VD, SD_VN=>YDSURF%SD_VN, SP_RR=>YDSURF%SP_RR, &
 & SP_SB=>YDSURF%SP_SB, SP_SG=>YDSURF%SP_SG, YDUPD=>YDSURF%YDUPD, &
 & TSPHY=>YRPHY2%TSPHY)

!    -------------------------------------------------------------------
!    -------------------------------------------------------------------
!*       1.    INITIALISATION
!    -------------------------------------------------------------------

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations

! Changed NGPTOT into IGPCOMP in order to pass properly
! the scan of NSLCORE values for the LAM models
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

CALL GSTATS(1227,0)
IF(.NOT.ALLOCATED(YDFIELDS%YRGMV%GMVT1)) THEN
  ALLOCATE(YDFIELDS%YRGMV%GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
!cdir collapse
    YDFIELDS%YRGMV%GMVT1(:,:,:,J)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF(.NOT.ALLOCATED(YDFIELDS%YRGMV%GMVT1S)) THEN
  ALLOCATE(YDFIELDS%YRGMV%GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
!cdir collapse
    YDFIELDS%YRGMV%GMVT1S(:,:,J)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF(.NOT.ALLOCATED(YDFIELDS%YRGFL%GFLT1)) THEN
  ALLOCATE(YDFIELDS%YRGFL%GFLT1(NPROMA,NFLEVG,NDIM1,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
!cdir collapse
    YDFIELDS%YRGFL%GFLT1(:,:,:,J)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
ENDIF

IF (.NOT.ALLOCATED(ZSLBUF1)) ALLOCATE(ZSLBUF1(YRSL%NASLB1,NFLDSLB1))
IF (YRSL%NSLPAD > 0)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NFLDSLB1
    ZSLBUF1(:,J)=HUGE(ZZZ)
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF (.NOT.ALLOCATED(ZSLBUF15)) ALLOCATE(ZSLBUF15(YRSL%NASLB1,NFLDSLB15))
IF (YRSL%NSLPAD > 0)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NFLDSLB15
    ZSLBUF15(:,J)=HUGE(ZZZ)
  ENDDO
!$OMP END PARALLEL DO
ENDIF

IF (.NOT.ALLOCATED(ZSLBUF2)) ALLOCATE(ZSLBUF2(NPROMA,NFLDSLB2,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
DO J=1,NGPBLKS
!cdir collapse
  ZSLBUF2(:,:,J)=0.0_JPRB
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1227,1)

IF(LEGBRAD .AND. MOD((NSTEP+1)*NINT(TSPHY),NPRACCL) == 0)THEN
  LEGBRAD_ACTIVE=.TRUE.
ELSE
  LEGBRAD_ACTIVE=.FALSE.
ENDIF 
ALLOCATE( ZGBRAD_OBS_BUF(NGPTOT) )
ALLOCATE( ZGBRAD_RR_BUF_TL(NGPTOT) )
ALLOCATE( IGBRAD_BUF(NGPTOT) )

IF(LERAINGG .AND. MOD((NSTEP+1)*NINT(TSPHY),3600) == 0)THEN
  LERAINGG_ACTIVE=.TRUE.
ELSE
  LERAINGG_ACTIVE=.FALSE.
ENDIF 
ALLOCATE( ZRAINGG_OBS_BUF(NGPTOT,NACCLX) )
ALLOCATE( ZRAINGG_RR_BUF_TL(NGPTOT,NACCLX) )
ALLOCATE( IRAINGG_BUF(NGPTOT,NACCLX) )

!    -------------------------------------------------------------------
!*       2.    DYNAMICS
!    -------------------------------------------------------------------

CALL GSTATS(1006,0)

IF(.NOT.LR2D) THEN

  CALL CPG_DRV_TL_OOPS(YDGEOMETRY,YDGMV,YDGMV5,YDSURF,&
   & CDCONF(4:4),IGPCOMP,YRSL,&
   & GMV,GMVS,GFL,&
   & ZSLBUF1,ZSLBUF2,YDGMV%GMVT1,YDGMV%GMVT1S,YDGFL%GFLT1,&
   & ZSLBUF15,GMV5,GMV5S,GFL5,PTRAJEC_oops)

  IF(CDCONF(6:6) == 'V' .AND. (.NOT.LOBSTL)) THEN
    DO JBL=1,NGPBLKS
      IF( LGRADSP ) THEN
        YDFIELDS%YRGMV%GMV(:,:,1:YT0%NDIM-2,IBL)=YDFIELDS%YRGMV%GMV(:,:,1:YT0%NDIM-2,IBL)+YDMTRAJ%YRGMV5%GMV5(:,:,1:YT5%NDIM,IBL)
      ELSE
        YDFIELDS%YRGMV%GMV(:,:,1:YT0%NDIM,IBL)=YDFIELDS%YRGMV%GMV(:,:,1:YT0%NDIM,IBL)+YDMTRAJ%YRGMV5%GMV5(:,:,1:YT5%NDIM,IBL)
      ENDIF
      YDFIELDS%YRGMV%GMVS(:,1:YT0%NDIMS,IBL)=YDFIELDS%YRGMV%GMVS(:,1:YT0%NDIMS,IBL)+YDMTRAJ%YRGMV5%GMV5S(:,1:YT5%NDIMS,IBL)
      YDFIELDS%YRGFL%GFL(:,:,1:NDIM0,IBL)=YDFIELDS%YRGFL%GFL(:,:,1:NDIM0,IBL)+YDMTRAJ%YRGFL5%GFL5(:,:,1:NDIM5,IBL)  
    ENDDO
  ENDIF

ELSE

!$OMP PARALLEL PRIVATE(JKGLO,ICEND,IBL,&
!$OMP&ZSLBUF1AUX,ZSLBUF15AUX,JROF,JFLD)

  IF (.NOT.ALLOCATED(ZSLBUF1AUX))  ALLOCATE(ZSLBUF1AUX(NPROMA,NFLDSLB1))
  IF (.NOT.ALLOCATED(ZSLBUF15AUX)) ALLOCATE(ZSLBUF15AUX(NPROMA,NFLDSLB15))

!$OMP DO SCHEDULE(DYNAMIC,1)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    CALL CPG2TL(YDGEOMETRY,YDGMV,CDCONF(4:4),ICEND,JKGLO,&
     & ZSLBUF1AUX,ZSLBUF2(1,1,IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),&
     & IBL,&
     & GMV(:,:,YT0%MU,IBL)  ,GMV(:,:,YT0%MV,IBL),&
     & GMV(:,:,YT0%MUL,IBL) ,GMV(:,:,YT0%MVL,IBL),&
     & GMV(:,:,YT0%MDIV,IBL),&
     & GMV(:,:,YT0%MVOR,IBL),GMVS(:,YT0%MSP,IBL),&
     & GMVS(:,YT0%MSPL,IBL),&
     & GMVS(:,YT0%MSPM,IBL),&
     & GMV(:,:,YT9%MU,IBL) ,GMV(:,:,YT9%MV,IBL),&
     & GMV(:,:,YT9%MDIV,IBL),&
     & GMVS(:,YT9%MSP,IBL),&
     & GMVS(:,YT9%MSPL,IBL),GMVS(:,YT9%MSPM,IBL),&
     & YDGMV%GMVT1(:,:,YT1%MU,IBL)  ,YDGMV%GMVT1(:,:,YT1%MV,IBL),&
     & YDGMV%GMVT1S(:,YT1%MSP,IBL),&
     & GMV5(:,:,YT5%MU,IBL)  ,GMV5(:,:,YT5%MV,IBL),&
     & GMV5(:,:,YT5%MUL,IBL) ,GMV5(:,:,YT5%MVL,IBL),&
     & GMV5(:,:,YT5%MDIV,IBL),&
     & GMV5(:,:,YT5%MVOR,IBL),GMV5S(:,YT5%MSP,IBL),&
     & GMV5S(:,YT5%MSPL,IBL),&
     & GMV5S(:,YT5%MSPM,IBL),PTRAJEC_oops%SLAG(IBL))  

    ! move data from blocked form to latitude (NASLB1) form
    IF (LSLAG) THEN
      DO JFLD=1,NFLDSLB1
        DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
          ZSLBUF1(YRSL%NSLCORE(JROF),JFLD)=ZSLBUF1AUX(JROF-JKGLO+1,JFLD)
        ENDDO
      ENDDO
    ENDIF

    IF(CDCONF(6:6) == 'V' .AND. (.NOT.LOBSTL)) THEN
      IF( LGRADSP ) THEN
        GMV(:,:,1:YT0%NDIM-2,IBL)=GMV(:,:,1:YT0%NDIM-2,IBL)+GMV5(:,:,1:YT5%NDIM,IBL)
      ELSE
        GMV(:,:,1:YT0%NDIM,IBL)=GMV(:,:,1:YT0%NDIM,IBL)+GMV5(:,:,1:YT5%NDIM,IBL)
      ENDIF
      GMVS(:,1:YT0%NDIMS,IBL)=GMVS(:,1:YT0%NDIMS,IBL)+GMV5S(:,1:YT5%NDIMS,IBL)
      GFL(:,:,1:NDIM0,IBL)=GFL(:,:,1:NDIM0,IBL)+GFL5(:,:,1:NDIM5,IBL)  
    ENDIF
  ENDDO
!$OMP END DO
  IF (ALLOCATED(ZSLBUF1AUX)) DEALLOCATE(ZSLBUF1AUX)
  IF (ALLOCATED(ZSLBUF15AUX)) DEALLOCATE(ZSLBUF15AUX)

!$OMP END PARALLEL

ENDIF ! LR2D

CALL GSTATS(1006,1)

!    -------------------------------------------------------------------
!*       3.    SEMI_LAGRANGIAN INTERPOLATION
!    -------------------------------------------------------------------

IF(LSLAG.AND..NOT.LR2D)THEN

  CALL CALL_SL_TL(YDGEOMETRY,YDGMV,YRSL,ZSLBUF1,ZSLBUF15,ZSLBUF2,YDGMV%GMVT1,YDGMV%GMVT1S,YDGFL%GFLT1)

  DEALLOCATE(ZSLBUF1)
  DEALLOCATE(ZSLBUF15)

ENDIF

IF (LEGBRAD_ACTIVE) THEN 
  CALL GBRAD_GET_TL(YDGEM,ZGBRAD_OBS_BUF,IGBRAD_BUF)
ENDIF

IF (LERAINGG_ACTIVE) THEN 
  CALL RAINGG_GET_TL(YDGEM,ZRAINGG_OBS_BUF,IRAINGG_BUF)
ENDIF

!    -------------------------------------------------------------------
!*       4.    ECMWF Physics (Tangent Linear)
!    -------------------------------------------------------------------


IF(LEPHYS .AND. LETRAJP .AND. .NOT.LR2D)THEN

!! OLIVIER : deal with the trajectory type change
#ifdef FALSE
  CALL EC_PHYS_DRV_TL(YDGEOMETRY,YDGMV,YDSURF,IGPCOMP,&
    & ZSLBUF2,&
    & GMV,GMVS,GFL,GFL5,YDGMV%GMVT1,YDGMV%GMVT1S,YDGFL%GFLT1,&
    & SP_SB,SP_SG,SP_RR,SD_VN,SD_VD,&
    & GPFORCEU(:,:,:,0),GPFORCEV(:,:,:,0),&
    & GPFORCET(:,:,:,0),GPFORCEQ(:,:,:,0),&
    & ZGBRAD_OBS_BUF,ZGBRAD_RR_BUF_TL,IGBRAD_BUF,&
    & ZRAINGG_OBS_BUF,ZRAINGG_RR_BUF_TL,IRAINGG_BUF,&
    & PTRAJEC_oops)
#endif

  ! Tag that surface fields have been updated
  YDUPD%L_OK=.TRUE.

ENDIF

IF(LEGBRAD_ACTIVE)THEN
  CALL GBRAD_PUT_TL(YDGEM,ZGBRAD_RR_BUF_TL,IGBRAD_BUF)
ENDIF

IF(LERAINGG_ACTIVE)THEN
  CALL RAINGG_PUT_TL(YDGEM,ZRAINGG_RR_BUF_TL,IRAINGG_BUF)
ENDIF

!    -------------------------------------------------------------------
!*       5.    TRANSFER TO T+DT ARRAYS
!    -------------------------------------------------------------------

IF(.NOT.LR2D) THEN
  CALL CPGLAGTL(YDGEOMETRY,YDGMV,IGPCOMP,ZSLBUF2,&
   & GMV,GMVS,GFL,YDGMV%GMVT1,YDGMV%GMVT1S,YDGFL%GFLT1)
ELSE
  CALL GSTATS(1008,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,IBL)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    CALL CPG2LAGTL(YDGEOMETRY,YDGMV,ICEND,YRSL,IBL,&
     & ZSLBUF1,ZSLBUF2(1,1,IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),&
     & YDGMV%GMVT1(:,:,YT1%MU,IBL)  ,YDGMV%GMVT1(:,:,YT1%MV,IBL),&
     & YDGMV%GMVT1S(:,YT1%MSP,IBL))  
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1008,1)
ENDIF ! LR2D

!    -------------------------------------------------------------------
!*       6.    DEALLOCATIONS
!    -------------------------------------------------------------------

IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
IF (ALLOCATED(ZSLBUF15)) DEALLOCATE(ZSLBUF15)
IF (ALLOCATED(ZSLBUF2)) DEALLOCATE(ZSLBUF2)

DEALLOCATE( ZGBRAD_OBS_BUF, ZGBRAD_RR_BUF_TL, IGBRAD_BUF )
DEALLOCATE( ZRAINGG_OBS_BUF, ZRAINGG_RR_BUF_TL, IRAINGG_BUF )

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GP_MODEL_TL_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE GP_MODEL_TL_OOPS
