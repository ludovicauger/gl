#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE VPOS(LDHPOS,YDFPVAB,YDGEOMETRY,YDSURF,YDXFU,KCUFNR,PMCUF,YDML_GCONF,YDDYN,YDML_PHY_MF, &
 & KST,KEND,KSTGLO,KGFL,KGMV,KGMVS,CDCONF,YDIN_GFL,YDGFL,YDIN_GMV,PGMV,PGMVS,PGFL,PAUX)

!**** *VPOS*  - VERTICAL POST-PROCESSING - FULL POS

! PURPOSE.
! --------
!  Full-POS interface to POS.

! INTERFACE.
! ----------
!   *CALL* *VPOS*

! EXPLICIT ARGUMENTS
! --------------------
! LDHPOS       : .TRUE. if any horizontal gridpoint post-processing (core or E-zone)
! KST,KEND     : First and last adress of computation in NPROMA-sized arrays
! KSTGLO       : Start adress of computation in NGPTOT-sized arrays
! KGFL         : Number of GFL fields in PGFL
! KGMV         : Number of GMV fields in PGMV
! KGMVS        : Number of GMVS fields in PGMVS
! CDCONF       : Configuration of work (used in POS to know the vertical coord of interpolation)
! YDIN_GFL     : Pointers allowing to retrieve individual fields in PGFL
! YDGFL        : says if GFL is active or not
! YDIN_GMV     : Pointers allowing to retrieve individual fields in PGMV and PGMVS
! PGMV         : GMV fields
! PGMVS        : GMVS fields
! PGFL         : GFL fields
! PAUX         : output data to remain not spectrally fitted
! PMCUF        : monitoring of coupling update frequency 

! IMPLICIT ARGUMENTS
! --------------------

! METHOD.
! -------
!   SEE DOCUMENTATION

! EXTERNALS.
! ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : (Fev 2002) Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-08-12 gfl
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. Engelen      15-Mar-2005 Greenhouse Gases
!      A. Untch      15-Mar-2005 Aerosols
!      G. Hello     : 05-01-26 arome gfl
!      R. El Ouaraini & R. El Khatib : 05-07-28 Full-pos of CUF fields
!      M. Bellus    : 29-Sep-2006 Prognostic convection and MAC scheme (ALARO-0)
!      S. Serrar    : 07-09-2006 include tracers used for diagnostics only (GEMS)
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      S. Serrar    : 22-03-2007 Post-Process ERA40 diagnostic fields
!      S. Serrar    : 17-07-2007 Two GFL fields methane related
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      K. Yessad (Aug 2009): rewrite vertical interpolator in post-processing.
!      H. Hersbach  : 01-04-2011 auxiliary diagnostic radiation fields
!      K. Yessad (Dec 2011): various contributions.
!      R. El Khatib : 23-Mar-2012 Fix bounds checking issues
!      R. El Khatib 20-Aug-2012 GAUXBUF removed and replaced by HFPBUF
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      K. Yessad (June 2017): Introduce NHQE model.
!      R. El Khatib 11-Oct-2017 Optimization (use pointers rather than copies)
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE MODEL_PHYSICS_MF_MOD   , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOMDYN                 , ONLY : TDYN
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX     , ONLY : TSURF
USE PARKIND1               , ONLY : JPIM     ,JPRB
USE YOMHOOK                , ONLY : LHOOK    ,DR_HOOK
USE YOMCT0                 , ONLY : LNHDYN, LNHQE
USE YOMDYNA                , ONLY : LRWSDLR
USE YOMFPDIM               , ONLY : NFPGT1   ,NFPAUXB
USE YOMCST                 , ONLY : RG
USE YOMSTA                 , ONLY : RDTDZ1,NLEXTRAP
USE YOMXFU                 , ONLY : TXFU
USE YOMVPOS                , ONLY : XFPLEV   ,NXFPLEV
USE YOMOMPDIST             , ONLY : GPP
USE TYPE_GFLFLDS           , ONLY : TYPE_IGFLFLDD,TYPE_LGFLFLDD
USE TYPE_GMVS              , ONLY : TYPE_T0
USE INTDYN_MOD             , ONLY : YYTXYB
USE YOMVERT  , ONLY : TVAB
USE PARDIM                 , ONLY : JPNPPM

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL            ,INTENT(IN)    :: LDHPOS
TYPE(TVAB)         ,INTENT(IN)    :: YDFPVAB
TYPE(GEOMETRY)     ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)        ,INTENT(IN)    :: YDSURF
TYPE(TDYN)         ,INTENT(IN)    :: YDDYN
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(IN)  :: YDML_GCONF
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(IN)  :: YDML_PHY_MF
TYPE(TXFU)         ,INTENT(IN), TARGET    :: YDXFU
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KCUFNR
REAL(KIND=JPRB)    ,INTENT(IN)    :: PMCUF(YDGEOMETRY%YRDIM%NPROMA,KCUFNR)
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KST 
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KGFL
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KGMV
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KGMVS
CHARACTER(LEN=1)   ,INTENT(IN)    :: CDCONF 
TYPE(TYPE_IGFLFLDD),INTENT(IN)    :: YDIN_GFL
TYPE(TYPE_LGFLFLDD),INTENT(IN)    :: YDGFL
TYPE(TYPE_T0)      ,INTENT(IN)    :: YDIN_GMV
REAL(KIND=JPRB)    ,INTENT(IN), TARGET    :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,KGMV) 
REAL(KIND=JPRB)    ,INTENT(IN)    :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,KGMVS) 
REAL(KIND=JPRB)    ,INTENT(IN), TARGET    :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,KGFL) 
REAL(KIND=JPRB)    ,INTENT(OUT)   :: PAUX(YDGEOMETRY%YRDIM%NPROMA,NFPAUXB)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JROF, JLEV, IBL

REAL(KIND=JPRB) :: ZDTDZSG    ! dT/g.dZ

REAL(KIND=JPRB) :: ZTSI(YDGEOMETRY%YRDIM%NPROMA)           ! Interpolated surface temperature
REAL(KIND=JPRB), POINTER :: ZXTCLS(:), ZXRHCLS(:), ZXQCLS(:)
REAL(KIND=JPRB), POINTER :: ZXUCLS(:), ZXVCLS(:), ZXNUCLS(:), ZXVNCLS(:)
REAL(KIND=JPRB), POINTER :: ZOROG(:),ZOROGL(:),ZOROGM(:)
REAL(KIND=JPRB), POINTER :: ZGEMU(:),ZGELAM(:)
REAL(KIND=JPRB), POINTER :: ZRCORI(:),ZGM(:)
REAL(KIND=JPRB), POINTER :: ZGRHL(:,:)
REAL(KIND=JPRB), POINTER :: ZT(:,:)
REAL(KIND=JPRB), POINTER :: ZTL(:,:)
REAL(KIND=JPRB), POINTER :: ZTM(:,:)
REAL(KIND=JPRB), TARGET  :: ZXDUMM(YDGEOMETRY%YRDIM%NPROMA)

REAL(KIND=JPRB),ALLOCATABLE :: ZIPH(:,:), ZIPF(:,:), ZTSEA(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ctstar.intfb.h"
#include "gphpre.intfb.h"
#include "phymfpos.intfb.h"
#include "pos.intfb.h"
#include "gnhqe_conv_tempe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDVAB=>YDGEOMETRY%YRVAB, YDSTADLR=>YDGEOMETRY%YRSTADLR, YDPHY=>YDML_PHY_MF%YRPHY, &
 & YDDIMF=>YDML_GCONF%YRDIMF)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, NPROMDLR=>YDDIM%NPROMDLR, &
 & NPROMVC=>YDDIM%NPROMVC, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LMPHYS=>YDPHY%LMPHYS, &
 & SD_DI=>YDSURF%SD_DI, SD_VD=>YDSURF%SD_VD, SD_VF=>YDSURF%SD_VF, &
 & SD_VV=>YDSURF%SD_VV, SD_XA=>YDSURF%SD_XA, SD_XR=>YDSURF%SD_XR, &
 & SP_RR=>YDSURF%SP_RR, SP_SG=>YDSURF%SP_SG, YSD_VD=>YDSURF%YSD_VD, &
 & YSD_VF=>YDSURF%YSD_VF, YSP_RR=>YDSURF%YSP_RR)
!     ------------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------

IBL=(KSTGLO-1)/NPROMA+1

ZDTDZSG=RDTDZ1/RG

ZRCORI => YDGEOMETRY%YRGSGEOM(IBL)%RCORI(:)
ZGM    => YDGEOMETRY%YRGSGEOM(IBL)%GM(:)
ZGEMU  => YDGEOMETRY%YRGSGEOM(IBL)%GEMU(:)
ZGELAM => YDGEOMETRY%YRGSGEOM(IBL)%GELAM(:)
ZOROG  => YDGEOMETRY%YROROG(IBL)%OROG(:)
ZOROGL => YDGEOMETRY%YROROG(IBL)%OROGL(:)
ZOROGM => YDGEOMETRY%YROROG(IBL)%OROGM(:)


IF (LNHQE) THEN
  ! Conversion Tt -> T and grad(Tt) -> grad (T) with some approximations.
  ! Below calculations, in particuliar POS and PHYMFPOS, are assumed to work with T and grad(T),
  ! and must ignore the 'NHQE' aspects. POS and PHYMFPOS work like with the NHEE model.
  ALLOCATE(ZT(NPROMA,NFLEVG))
  ALLOCATE(ZTL(NPROMA,NFLEVG))
  ALLOCATE(ZTM(NPROMA,NFLEVG))
  DO JLEV=1,NFLEVG
    ZT (:,JLEV) = PGMV(:,JLEV,YDIN_GMV%MT)
    ZTL(:,JLEV) = PGMV(:,JLEV,YDIN_GMV%MTL)
    ZTM(:,JLEV) = PGMV(:,JLEV,YDIN_GMV%MTM)
  ENDDO
  CALL GNHQE_CONV_TEMPE(YDGEOMETRY,.TRUE.,1,KST,KEND,PGMV(1,1,YDIN_GMV%MSPD),PGMVS(1,YDIN_GMV%MSP),ZT,&
   & KDDER=2,PQCHAL=PGMV(1,1,YDIN_GMV%MSPDL),PQCHAM=PGMV(1,1,YDIN_GMV%MSPDM),PTL=ZTL,PTM=ZTM)
ELSE
  ZT  => PGMV(:,1:JLEV,YDIN_GMV%MT)
  ZTL => PGMV(:,1:JLEV,YDIN_GMV%MTL)
  ZTM => PGMV(:,1:JLEV,YDIN_GMV%MTM)
ENDIF

! ky: from this line, one should use (ZT,ZTL,ZTM), not the content of PGMV.

IF (LMPHYS) THEN
  DO JROF=KST,KEND
    ZTSI(JROF)=SP_RR(JROF,YSP_RR%YT%MP0,IBL)
  ENDDO
ELSE
  ! ECMWF: only one T profile
  !  ZTSI extrapolated from T(NLEXTRAP)
  ! Compute surface temperatures :
  ALLOCATE(ZIPH(NPROMA,0:NFLEVG))
  ALLOCATE(ZIPF(NPROMA,NFLEVG))
  ALLOCATE(ZTSEA(NPROMA))
  DO JROF=KST,KEND
    ZIPH(JROF,NFLEVG)=EXP(PGMVS(JROF,YDIN_GMV%MSP))
  ENDDO
  CALL GPHPRE(NPROMA,NFLEVG,KST,KEND,YDVAB,ZIPH,PRESF=ZIPF)
  IF (LNHDYN.AND.LRWSDLR) THEN
    ! ZIPH and ZIPF contain "presim", but CTSTAR requires something
    ! looking like "prehyd": simplified conversion done using a reference
    ! profile of "presim/prehyd".
    DO JROF=KST,KEND
      ZIPH(JROF,NFLEVG)=(1.0_JPRB/EXP(YDSTADLR%RCORPDH(NFLEVG)))*ZIPH(JROF,NFLEVG)
      ZIPF(JROF,NLEXTRAP)=(1.0_JPRB/EXP(YDSTADLR%RCORPDF(NLEXTRAP)))*ZIPF(JROF,NLEXTRAP)
    ENDDO
  ENDIF
  CALL CTSTAR(NPROMA,KST,KEND,ZT(:,NLEXTRAP),ZIPH(1,NFLEVG),&
   & ZIPF(1,NLEXTRAP),ZOROG,ZTSI,ZTSEA)  
  DEALLOCATE(ZIPH)
  DEALLOCATE(ZIPF)
  DEALLOCATE(ZTSEA)
ENDIF

!*       2.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------

CALL POS(LDHPOS,YDFPVAB,YDGEOMETRY,YDSURF,YDML_GCONF,YDDYN,YDPHY,NPROMA,NPROMVC,NPROMDLR,KST,KEND,&
 & NXFPLEV,KGFL,NFPGT1,NFPAUXB,NFLEVG,JPNPPM,CDCONF,&
 & YDIN_GFL,YDGFL,ZRCORI,ZGM,ZOROG,ZOROGL,ZOROGM,&
 & XFPLEV,ZTSI,PGMV(1,1,YDIN_GMV%MEDOT),&
 & PGMV(1,1,YDIN_GMV%MU),PGMV(1,1,YDIN_GMV%MUL),PGMV(1,1,YDIN_GMV%MDIV),&
 & PGMV(1,1,YDIN_GMV%MV),PGMV(1,1,YDIN_GMV%MVL),PGMV(1,1,YDIN_GMV%MVOR),&
 & ZT,ZTL,ZTM,&
 & PGMV(1,1,YDIN_GMV%MSPD),PGMV(1,1,YDIN_GMV%MSPDL),PGMV(1,1,YDIN_GMV%MSPDM),&
 & PGMV(1,1,YDIN_GMV%MSVD),PGMV(1,1,YDIN_GMV%MNHX),&
 & PGMVS(1,YDIN_GMV%MSP),PGMVS(1,YDIN_GMV%MSPL),PGMVS(1,YDIN_GMV%MSPM),PGFL,&
 & SD_XA(:,:,:,IBL),SD_XR(:,:,:,IBL),SD_DI(:,:,:,IBL),KCUFNR,PMCUF(:,:),&
 & GPP(:,:,IBL),PAUX)

!*       3.    PERFORM PHYSICO-DYNAMIC POST-PROCESSING OVER THE MODEL SURFACE
!              --------------------------------------------------------------

IF(YDGFL%LLG) THEN
  IF (YDGFL%LLH) THEN
    ALLOCATE(ZGRHL(NPROMA,NFLEVG))
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZGRHL(JROF,JLEV)=PGFL(JROF,JLEV,YDIN_GFL%IG)+PGFL(JROF,JLEV,YDIN_GFL%IH)
      ENDDO
    ENDDO
  ELSE
    ZGRHL => PGFL(:,1:NFLEVG,YDIN_GFL%IG)
  ENDIF
ELSE
  ALLOCATE(ZGRHL(NPROMA,NFLEVG))
  ZGRHL(:,:)=0._JPRB
ENDIF

ZXDUMM(:)=HUGE(1._JPRB)
IF (YDXFU%YXFUPT%MXTCLS > 0) THEN
  ZXTCLS => YDXFU%XFUBUF(:,YDXFU%YXFUPT%MXTCLS,IBL)
ELSE
  ZXTCLS => ZXDUMM(:)
ENDIF
IF (YDXFU%YXFUPT%MXRHCLS > 0) THEN
  ZXRHCLS => YDXFU%XFUBUF(:,YDXFU%YXFUPT%MXRHCLS,IBL)
ELSE
  ZXRHCLS => ZXDUMM(:)
ENDIF
IF (YDXFU%YXFUPT%MXQCLS > 0) THEN
  ZXQCLS => YDXFU%XFUBUF(:,YDXFU%YXFUPT%MXQCLS,IBL)
ELSE
  ZXQCLS => ZXDUMM(:)
ENDIF
IF (YDXFU%YXFUPT%MXUCLS > 0) THEN
  ZXUCLS => YDXFU%XFUBUF(:,YDXFU%YXFUPT%MXUCLS,IBL)
ELSE
  ZXUCLS => ZXDUMM(:)
ENDIF
IF (YDXFU%YXFUPT%MXVCLS > 0) THEN
  ZXVCLS => YDXFU%XFUBUF(:,YDXFU%YXFUPT%MXVCLS,IBL)
ELSE
  ZXVCLS => ZXDUMM(:)
ENDIF
IF (YDXFU%YXFUPT%MXNUCLS > 0) THEN
  ZXNUCLS => YDXFU%XFUBUF(:,YDXFU%YXFUPT%MXNUCLS,IBL)
ELSE
  ZXNUCLS => ZXDUMM(:)
ENDIF
IF (YDXFU%YXFUPT%MXNVCLS > 0) THEN
  ZXNVCLS => YDXFU%XFUBUF(:,YDXFU%YXFUPT%MXNVCLS,IBL)
ELSE
  ZXNVCLS => ZXDUMM(:)
ENDIF

CALL PHYMFPOS(LDHPOS,YDGEOMETRY,YDSURF,YDML_GCONF%YRRIP,YDML_PHY_MF,NPROMA,NPROMDLR,KST,KEND,NFPAUXB,NFPGT1,KGFL,YDIN_GFL,YDGFL,&
 & ZOROG,ZGM,ZGEMU,ZGELAM,PGMV(1,1,YDIN_GMV%MU),PGMV(1,1,YDIN_GMV%MV),&
 & ZT,PGMV(1,1,YDIN_GMV%MSPD),ZGRHL,PGFL,PGMVS(1,YDIN_GMV%MSP),&
 & SP_RR(:,:,IBL),SP_SG(:,:,IBL),SD_VF(:,:,IBL),SD_VV(:,:,IBL),&
 & ZXTCLS,ZXRHCLS,ZXQCLS,ZXUCLS,ZXVCLS,ZXNUCLS,ZXNVCLS,PAUX,GPP(:,:,IBL))

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('VPOS',1,ZHOOK_HANDLE)

END SUBROUTINE VPOS
