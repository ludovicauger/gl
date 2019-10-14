#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DRV_AD(YDGEOMETRY,YDGMV,YDGMV5,YDSURF5,YDMODEL, &
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF,KGPCOMP,YDSL,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT IN TL.
 & PGMV,PGMVS,PGFL,&
 !---------------------------------------------------------------------
 ! - OUTPUT IN TL.
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1,&
 !---------------------------------------------------------------------
 ! - TRAJECTORY .
 & PGMV5,PGMV5S,PGFL5,PTRAJEC,PTRAJEC_OOPS)

!**** *CPG_DRV_AD* - Adjoint grid point calculations driver..

!     Purpose.
!     --------
!           Adjoint grid point calculations driver routine.

!**   Interface.
!     ----------
!        *CALL* *CPG_DRV_AD*

!        Explicit arguments :
!        --------------------

!      INPUT:
!      ------
!       CDCONF         : configuration of work
!       KGPCOMP        : total number of grid points:
!                        ndglg*ndlon in global / ndguxg*ndlon in LAM
!                        used for model computations.
!       YDSL           : SL_STRUCT definition

!      INPUT/OUTPUT IN TL:
!      -------------------
!       PGMV           : upper air GMV variables at t and t-dt.
!       PGMVS          : surface GMV variables at t and t-dt.
!       PGFL           : unified_treatment grid-point fields at t

!      OUTPUT IN TL:
!      -------------
!       PB1            : "SLBUF1" buffer for interpolations in SL scheme.
!       PB2            : "SLBUF2" buffer.
!       PGMVT1         : upper air GMV variables buffer.
!       PGMVT1S        : surface GMV variables buffer.
!       PGFLT1         : GFL variables buffer.

!      TRAJECTORY:
!      -----------
!       PGMV5          : upper air GMV variables at t and t-dt.
!       PGMV5S         : surface GMV variables at t and t-dt.
!       PGFL5          : unified_treatment grid-point fields at t

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Tomas Wilhelmsson  *ECMWF*
!      Original     : 2012-04-02

!     Modifications.
!     --------------
!   K. Yessad (Nov 2012): simplify testings.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling.
!   M. Diamantakis (Feb 2014): add code for LSETTLSVF option
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!   E. Arbogast (Sep 2018): SURF comes from trajectory and is intent IN
!     ------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE TYPE_MODEL         , ONLY : MODEL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT
USE YOMCT0             , ONLY : LSLAG
USE YOMCT3             , ONLY : NSTEP
USE EINT_MOD           , ONLY : SL_STRUCT
USE MPL_MODULE         , ONLY : MPL_ALLREDUCE
USE YOMMP0             , ONLY : MYPROC, NPROC
USE YOMTRAJ            , ONLY : TRAJ_TYPE
USE YOMTRAJ_OOPS       , ONLY : TRAJ_TYPE_OOPS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV5
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF5
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDSL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM, &
 &                                       YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,YDMODEL%YRML_DYN%YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDMODEL%YRML_DYN%YRPTRSLB2%NFLDSLB2,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM,&
 &                                         YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM1, &
 &                                         YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV5%YT5%NDIM,&
 &                                        YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(YDGEOMETRY%YRDIM%NPROMA,YDGMV5%YT5%NDIMS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM5, &
 &                                        YDGEOMETRY%YRDIM%NGPBLKS)
TYPE(TRAJ_TYPE)        ,OPTIONAL,INTENT(IN)    :: PTRAJEC
TYPE(TRAJ_TYPE_OOPS)   ,OPTIONAL,INTENT(IN)    :: PTRAJEC_OOPS
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZDT, ZDTPHY, ZTE, ZBETADT

INTEGER(KIND=JPIM) :: JKGLO, JLEV
INTEGER(KIND=JPIM) :: IBL
INTEGER(KIND=JPIM) :: ISETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: IWSETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NGPBLKS)

LOGICAL :: LLRSTEP
LOGICAL :: LLSTR
LOGICAL :: LLUSEPB1

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cpgad.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPG_DRV_AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDDYN=>YDMODEL%YRML_DYN%YRDYN, &
 & YDPTRSLB1=>YDMODEL%YRML_DYN%YRPTRSLB1, &
  & YDPTRSLB2=>YDMODEL%YRML_DYN%YRPTRSLB2,YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YGFL=>YDMODEL%YRML_GCONF%YGFL)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIM5=>YGFL%NDIM5, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, NPROMM=>YDDIM%NPROMM, &
 & NPROMNH=>YDDIM%NPROMNH, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & BETADT=>YDDYN%BETADT, LSETFSTAT=>YDDYN%LSETFSTAT, LSETTLSVF=>YDDYN%LSETTLSVF, &
 & NFLEVSF=>YDDYN%NFLEVSF, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG, RSTRET=>YDGEM%RSTRET, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & YT5=>YDGMV5%YT5, &
 & NFLDSLB1=>YDPTRSLB1%NFLDSLB1, &
 & NFLDSLB2=>YDPTRSLB2%NFLDSLB2, &
 & TDT=>YDRIP%TDT)
!     ------------------------------------------------------------------

!*       1.    Local scalar initializations.
!              -----------------------------

IF(NSTEP > 0) THEN
  LLRSTEP=.FALSE.
ELSE
  LLRSTEP=.TRUE.
ENDIF

LLUSEPB1=LSLAG

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

! * Time dimension.
ZDT=0.0_JPRB
ZDTPHY=0.0_JPRB
ZTE=0.0_JPRB
IF (CDCONF == 'A') THEN
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=1.0_JPRB
  ZBETADT=BETADT
ELSE
  WRITE(NULOUT,*)'*********ERROR ON CDCONF'
  CALL ABOR1('CPG_DRV_AD: ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IBL)

DO JKGLO=1,KGPCOMP,NPROMA

  IBL=(JKGLO-1)/NPROMA+1

  IF(PRESENT(PTRAJEC))THEN
   CALL CPGAD(YDGEOMETRY,YDGMV,YDGMV5,YDSURF5,&
   & YDMODEL,LLRSTEP,LLUSEPB1,LLSTR,&
   & KGPCOMP,JKGLO,IBL,&
   & ZDT,ZDTPHY,ZTE,ZBETADT,YDSL,&
   & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL),&
   & IWSETTLOFF(1,IBL),PB1,PB2(1,1,IBL),PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),&
   & PGFLT1(1,1,1,IBL),PGMV5(1,1,1,IBL),PGMV5S(1,1,IBL),PGFL5(1,1,1,IBL),&
   & PTRAJEC%PHYS(IBL),PTRAJEC%PHYS_TLAD(IBL),PTRAJEC%SRFC(IBL),PTRAJEC%CST(IBL),&
   & PTRAJEC%SLAG(IBL))
  ELSE
   CALL CPGAD(YDGEOMETRY,YDGMV,YDGMV5,YDSURF5,&
   & YDMODEL,LLRSTEP,LLUSEPB1,LLSTR,&
   & KGPCOMP,JKGLO,IBL,&
   & ZDT,ZDTPHY,ZTE,ZBETADT,YDSL,&
   & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),PGFL(1,1,1,IBL),&
   & IWSETTLOFF(1,IBL),PB1,PB2(1,1,IBL),PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),&
   & PGFLT1(1,1,1,IBL),PGMV5(1,1,1,IBL),PGMV5S(1,1,IBL),PGFL5(1,1,1,IBL),&
   & PTRAJEC_OOPS%PHYS(IBL),PTRAJEC_OOPS%PHYS_TLAD(IBL),PTRAJEC_OOPS%SRFC(IBL),PTRAJEC_OOPS%CST(IBL),&
   & PTRAJEC_OOPS%SLAG(IBL))
  ENDIF

ENDDO

!$OMP END PARALLEL DO

IF (LSETTLSVF.AND.NSTEP>0.AND.LSETFSTAT) THEN
  ISETTLOFF=0
  DO JLEV=1,NFLEVSF
    DO IBL=1,NGPBLKS
      ISETTLOFF(JLEV)=ISETTLOFF(JLEV)+IWSETTLOFF(JLEV,IBL)
    ENDDO
  ENDDO
 
  IF (NPROC>1) THEN
    CALL MPL_ALLREDUCE( ISETTLOFF,'SUM',LDREPROD=.FALSE.,CDSTRING='CPG_DRV_AD:')
  ENDIF

  IF (MYPROC == 1) THEN
    DO JLEV=1,NFLEVSF
      WRITE(NULOUT,*) 'ADJ MODEL % of pts extrapolation is off at lev:',JLEV,&
        & 'is:',100.*ISETTLOFF(JLEV)/NGPTOTG
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG_DRV_AD',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DRV_AD
